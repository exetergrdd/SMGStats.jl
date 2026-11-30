#=
    local_nrl.jl: High-resolution sliding-window local autocorrelation & 2D spectral NRL
    analysis along individual single-molecule chromatin fibers (ModAllFireRead).
=#

using LinearAlgebra

struct LocalNRLWorkspace
    raw_1bp::VectorBuffer{Float64}
    binned::VectorBuffer{Float64}
    win_buf::VectorBuffer{Float64}
    weights::VectorBuffer{Float64}
    ac_signal::Vector{Float64}
    detrended::Vector{Float64}
    spec_buf::Vector{Float64}
    lags_bp::Vector{Float64}
    periods::Vector{Float64}
    cos_table::Matrix{Float64} # (n_periods, n_lags) for contiguous BLAS gemv!
    dx::Int
    min_lag_bin::Int
    max_lag_bins::Int
    detrend_half_w::Int
end

"""
    cosine_template_matrix(lags_bp::AbstractVector{<:Real}, periods::AbstractVector{<:Real}; min_lag_bp::Real=70.0, lag_decay_bp::Real=500.0) -> Matrix{Float64}

Constructs the `(n_periods, n_lags)` cosine matched-filter matrix `C` where lags `< min_lag_bp`
(intra-linker self-correlation) receive zero weight and lags `>= min_lag_bp` are weighted by a
Blackman–Tukey exponential decay `w(τ) ∝ exp(-(τ - min_lag_bp) / lag_decay_bp)` normalized so `sum(w) == 1`.
Multiplying `C * detrended_ac` yields the 2D NRL spectrogram `(n_periods × n_windows)`.
"""
function cosine_template_matrix(
    lags_bp::AbstractVector{<:Real},
    periods::AbstractVector{<:Real};
    min_lag_bp::Real = 70.0,
    lag_decay_bp::Real = 500.0
)
    n_lags = length(lags_bp)
    n_periods = length(periods)
    min_l = Float64(min_lag_bp)
    decay = Float64(lag_decay_bp)

    lag_weights = zeros(Float64, n_lags)
    w_sum = 0.0
    @inbounds for l in 1:n_lags
        lag = Float64(lags_bp[l])
        if lag >= min_l
            w = (isfinite(decay) && decay > 0.0) ? exp(-(lag - min_l) / decay) : 1.0
            lag_weights[l] = w
            w_sum += w
        end
    end
    if w_sum > 0.0
        inv_w = 1.0 / w_sum
        @inbounds for l in 1:n_lags
            lag_weights[l] *= inv_w
        end
    end

    C = Matrix{Float64}(undef, n_periods, n_lags)
    @inbounds for l in 1:n_lags
        lag = Float64(lags_bp[l])
        wl  = lag_weights[l]
        if wl == 0.0
            for p in 1:n_periods
                C[p, l] = 0.0
            end
        else
            for p in 1:n_periods
                C[p, l] = wl * cos(2.0 * π * lag / Float64(periods[p]))
            end
        end
    end
    return C
end

function LocalNRLWorkspace(;
    dx::Int = 2,
    min_lag_bp::Int = 70,
    max_lag_bp::Int = 1200,
    lag_decay_bp::Real = 500.0,
    min_nrl::Real = 140.0,
    max_nrl::Real = 240.0,
    nrl_step::Real = 1.0,
    detrend_bp::Real = 160.0,
    init_bp_capacity::Int = 50_000
)
    max_lag_bins = max(4, fld(max_lag_bp, dx))
    min_lag_bin  = clamp(cld(min_lag_bp, dx), 1, max_lag_bins)
    lags_bp = Float64[k * dx for k in 1:max_lag_bins]
    periods = collect(Float64(min_nrl):Float64(nrl_step):Float64(max_nrl))
    n_lags = length(lags_bp)
    n_periods = length(periods)

    cos_table = cosine_template_matrix(lags_bp, periods; min_lag_bp=min_lag_bp, lag_decay_bp=lag_decay_bp)
    detrend_half_w = max(1, round(Int, detrend_bp / dx) ÷ 2)

    return LocalNRLWorkspace(
        VectorBuffer{Float64}(init_bp_capacity),
        VectorBuffer{Float64}(cld(init_bp_capacity, dx)),
        VectorBuffer{Float64}(2048),
        VectorBuffer{Float64}(2048),
        zeros(Float64, n_lags),
        zeros(Float64, n_lags),
        zeros(Float64, n_periods),
        lags_bp,
        periods,
        cos_table,
        dx,
        min_lag_bin,
        max_lag_bins,
        detrend_half_w
    )
end

struct LocalNRLReadResult
    read_index::Int
    chrom::String
    lp::Int
    rp::Int
    strand::Bool
    haplotype::UInt8
    label::String
    feature::Symbol
    dx::Int
    window_bp::Int
    step_bp::Int
    centers::Vector{Int}
    periods::Vector{Float64}
    lags_bp::Vector{Float64}
    expected_nrl::Vector{Float64}
    var_nrl::Vector{Float64}
    std_nrl::Vector{Float64}
    best_nrl::Vector{Float64}
    phasing_score::Vector{Float64}
    spectrogram::Matrix{Float64}    # (n_periods, n_windows), or (0, 0) when save_matrices=false
    autocor_matrix::Matrix{Float64} # (n_lags, n_windows), or (0, 0) when save_matrices=false
end

struct LocalNRLCohortResult
    loc::UnitRange{Int}
    feature::Symbol
    dx::Int
    window_bp::Int
    step_bp::Int
    centers::Vector{Int}
    periods::Vector{Float64}
    lags_bp::Vector{Float64}
    expected_nrl::Matrix{Float64}     # (n_windows, n_reads)
    var_nrl::Matrix{Float64}          # (n_windows, n_reads)
    std_nrl::Matrix{Float64}          # (n_windows, n_reads)
    best_nrl::Matrix{Float64}         # (n_windows, n_reads)
    phasing_score::Matrix{Float64}    # (n_windows, n_reads)
    mean_spectrogram::Matrix{Float64} # (n_periods, n_windows)
    read_results::Vector{LocalNRLReadResult}
end

"""
    extract_read_signal!(raw_buf::VectorBuffer{Float64}, bin_buf::VectorBuffer{Float64}, read::ModAllFireRead, span::UnitRange{Int}; kwargs...) -> Int

Extracts a 1D signal for a single `ModAllFireRead` over `span` into `raw_buf` and spatially averages
into `bin_buf` at resolution `dx` without allocating intermediate arrays. Returns the number of bins `n_bins`.
Defaults to `weight_fire = 1.0, weight_linker = 1.0, weight_nuc = 0.0` (clean binary linker/MSP indicator).
"""
function extract_read_signal!(
    raw_buf::VectorBuffer{Float64},
    bin_buf::VectorBuffer{Float64},
    read::ModAllFireRead,
    span::UnitRange{Int};
    feature::Symbol = :fire,
    dx::Int = 2,
    weight_fire::Float64 = 1.0,
    weight_linker::Float64 = 1.0,
    weight_nuc::Float64 = 0.0,
    weight_mod::Float64 = 1.0
)
    n_bp = length(span)
    start_coord = first(span)
    setlength!(raw_buf, n_bp)
    fill!(raw_buf, 0.0)

    if feature == :fire || feature == :fire_elem || feature == :linker
        @inbounds for (s, e, q) in read.msps
            is_fire_elem = q > 0.9 * 255
            if feature == :fire || (feature == :fire_elem && is_fire_elem) || (feature == :linker && !is_fire_elem)
                w_val = is_fire_elem ? weight_fire : weight_linker
                if w_val != 0.0
                    i_start = max(1, s - start_coord + 1)
                    i_stop  = min(n_bp, e - start_coord + 1)
                    for idx in i_start:i_stop
                        raw_buf[idx] += w_val
                    end
                end
            end
        end
    end

    if (feature == :fire || feature == :nuc) && weight_nuc != 0.0
        @inbounds for (s, e) in read.nucs
            i_start = max(1, s - start_coord + 1)
            i_stop  = min(n_bp, e - start_coord + 1)
            for idx in i_start:i_stop
                raw_buf[idx] += weight_nuc
            end
        end
    end

    if feature == :mod_6mA
        @inbounds for p in read.mods_6mA
            idx = p - start_coord + 1
            if 1 <= idx <= n_bp
                raw_buf[idx] += weight_mod
            end
        end
    elseif feature == :mod_5mC
        @inbounds for p in read.mods_5mC
            p_adj = read.strand ? p : p - 1
            idx = p_adj - start_coord + 1
            if 1 <= idx <= n_bp
                raw_buf[idx] += weight_mod
            end
        end
    elseif feature ∉ (:fire, :fire_elem, :linker, :nuc)
        throw(ArgumentError("Unsupported feature :$feature for local NRL analysis. Use :fire, :mod_6mA, :fire_elem, :linker, :nuc, or :mod_5mC."))
    end

    n_bins = cld(n_bp, dx)
    setlength!(bin_buf, n_bins)

    if dx == 1
        @inbounds for i in 1:n_bp
            bin_buf[i] = raw_buf[i]
        end
        return n_bins
    end

    @inbounds for b in 1:n_bins
        i1 = (b - 1) * dx + 1
        i2 = min(n_bp, b * dx)
        s = 0.0
        for i in i1:i2
            s += raw_buf[i]
        end
        bin_buf[b] = s / (i2 - i1 + 1)
    end

    return n_bins
end

"""
    extract_read_signal(read::ModAllFireRead, span::UnitRange{Int}=read.lp:read.rp; dx::Int=2, feature::Symbol=:fire, kwargs...) -> Vector{Float64}

Allocating convenience wrapper around `extract_read_signal!` for interactive notebook exploration.
"""
function extract_read_signal(
    read::ModAllFireRead,
    span::UnitRange{Int} = read.lp:read.rp;
    dx::Int = 2,
    feature::Symbol = :fire,
    weight_fire::Real = 1.0,
    weight_linker::Real = 1.0,
    weight_nuc::Real = 0.0,
    weight_mod::Real = 1.0
)
    n_bp = length(span)
    raw_buf = VectorBuffer{Float64}(n_bp)
    bin_buf = VectorBuffer{Float64}(cld(n_bp, dx))
    n_bins = extract_read_signal!(
        raw_buf, bin_buf, read, span;
        feature=feature, dx=dx,
        weight_fire=Float64(weight_fire),
        weight_linker=Float64(weight_linker),
        weight_nuc=Float64(weight_nuc),
        weight_mod=Float64(weight_mod)
    )
    return copy(view(bin_buf.data, 1:n_bins))
end

"""
    _fill_window_weights!(weights, w_bins::Int, kernel::Symbol=:tricube)

Populates spatial taper weights (`:tricube`, `:hann`, `:boxcar`, or `:gaussian`) of length `w_bins`.
"""
function _fill_window_weights!(weights::VectorBuffer{Float64}, w_bins::Int, kernel::Symbol=:tricube)
    setlength!(weights, w_bins)
    if kernel == :boxcar || kernel == :rect || w_bins <= 2
        fill!(weights, 1.0)
    elseif kernel == :hann || kernel == :hanning
        denom = Float64(w_bins - 1)
        @inbounds for i in 1:w_bins
            weights[i] = 0.5 * (1.0 - cos(2.0 * π * (i - 1) / denom))
        end
    elseif kernel == :tricube
        mid = 0.5 * (w_bins + 1)
        half = 0.5 * w_bins
        @inbounds for i in 1:w_bins
            u = min(1.0, abs(i - mid) / half)
            t = 1.0 - u * u * u
            weights[i] = t * t * t
        end
    elseif kernel == :gaussian
        mid = 0.5 * (w_bins + 1)
        sigma = 0.30 * w_bins
        inv_2s2 = 0.5 / (sigma * sigma)
        @inbounds for i in 1:w_bins
            d = i - mid
            weights[i] = exp(-(d * d) * inv_2s2)
        end
    else
        throw(ArgumentError("Unknown window kernel :$kernel. Choose from :tricube, :hann, :boxcar, or :gaussian."))
    end
    return weights
end

"""
    _local_weighted_autocor!(ac_signal, win_buf, signal_view, weights, max_lag_bins; min_active_bins=4) -> Bool

Computes the local tapered autocorrelation of `signal_view` across `1:max_lag_bins` in-place,
normalizing by the full-window tapered variance `var_0` (matching `StatsBase.autocor!` when `kernel == :boxcar`
and avoiding edge-truncation blowups on sparse reads).
Returns `false` (filling `ac_signal` with `NaN`) if fewer than `min_active_bins` bins are non-zero.
"""
function _local_weighted_autocor!(
    ac_signal::AbstractVector{Float64},
    win_buf::VectorBuffer{Float64},
    signal_view::AbstractVector{Float64},
    weights::AbstractVector{Float64},
    max_lag_bins::Int;
    min_active_bins::Int = 4,
    sqrt_weights::Union{Nothing, AbstractVector{Float64}} = nothing
)
    w_bins = length(signal_view)
    if w_bins <= max_lag_bins + 2
        fill!(ac_signal, NaN)
        return false
    end

    # 1. Weighted local mean & active bin count
    w_sum = 0.0
    wx_sum = 0.0
    n_active = 0
    @inbounds for i in 1:w_bins
        wi = weights[i]
        xi = signal_view[i]
        n_active += (xi > 0.0)
        w_sum += wi
        wx_sum += wi * xi
    end

    if n_active < min_active_bins || w_sum <= 1e-12
        fill!(ac_signal, NaN)
        return false
    end
    mu = wx_sum / w_sum

    # 2. Mean-center and apply spatial taper
    setlength!(win_buf, w_bins)
    var_0 = 0.0
    if isnothing(sqrt_weights)
        @inbounds for i in 1:w_bins
            z = (signal_view[i] - mu) * sqrt(weights[i])
            win_buf[i] = z
            var_0 += z * z
        end
    else
        @inbounds for i in 1:w_bins
            z = (signal_view[i] - mu) * sqrt_weights[i]
            win_buf[i] = z
            var_0 += z * z
        end
    end

    if var_0 <= 1e-12
        fill!(ac_signal, NaN)
        return false
    end
    inv_var0 = 1.0 / var_0

    # 3. Full-window variance-normalized autocorrelation at each lag
    z_data = win_buf.data
    @inbounds for k in 1:max_lag_bins
        n_pairs = w_bins - k
        num = 0.0
        @simd for i in 1:n_pairs
            num += z_data[i] * z_data[i + k]
        end
        ac_signal[k] = num * inv_var0
    end

    return true
end

"""
    _detrend_ac!(detrended::AbstractVector{Float64}, ac_signal::AbstractVector{Float64}, half_w::Int, min_lag_bin::Int=1)

High-pass filters an autocorrelation vector by subtracting a local moving average of half-width `half_w` bins.
Excludes intra-linker lags `1:(min_lag_bin - 1)` from the moving average so short-lag self-correlation spikes
do not create artificial rebound peaks around 140 bp.
"""
function _detrend_ac!(
    detrended::AbstractVector{Float64},
    ac_signal::AbstractVector{Float64},
    half_w::Int,
    min_lag_bin::Int = 1,
    max_valid_bin::Int = length(ac_signal)
)
    n = length(ac_signal)
    n_val = min(n, max_valid_bin)
    if n_val <= min_lag_bin || !isfinite(ac_signal[min_lag_bin])
        fill!(detrended, NaN)
        return detrended
    end
    start_b = clamp(min_lag_bin, 1, n_val)
    @inbounds for i in 1:(start_b - 1)
        detrended[i] = 0.0
    end
    @inbounds for i in start_b:n_val
        min_idx = max(start_b, i - half_w)
        max_idx = min(n_val, i + half_w)
        m = 0.0
        for j in min_idx:max_idx
            m += ac_signal[j]
        end
        detrended[i] = ac_signal[i] - m / (max_idx - min_idx + 1)
    end
    @inbounds for i in (n_val + 1):n
        detrended[i] = 0.0
    end
    return detrended
end

"""
    detrend_ac_matrix(AC::AbstractMatrix{Float64}, dx::Int; detrend_bp::Real=160.0, min_lag_bp::Real=70.0) -> Matrix{Float64}

Detrends every column of a 2D autocorrelation matrix `AC` (`n_lags × n_windows`) using a moving average
of width `detrend_bp` base pairs, excluding intra-linker lags `< min_lag_bp`.
"""
function detrend_ac_matrix(AC::AbstractMatrix{Float64}, dx::Int; detrend_bp::Real=160.0, min_lag_bp::Real=70.0)
    half_w = max(1, round(Int, detrend_bp / dx) ÷ 2)
    min_lag_bin = max(1, cld(round(Int, min_lag_bp), dx))
    AC_det = similar(AC, Float64)
    for k in axes(AC, 2)
        _detrend_ac!(view(AC_det, :, k), view(AC, :, k), half_w, min_lag_bin)
    end
    return AC_det
end

"""
    spectral_nrl_moments(spec_col::AbstractVector{Float64}, periods::AbstractVector{Float64}; power::Real=2.0, lobe_half_width::Real=15.0)

Computes the local-lobe mode `expected_nrl`, local mode variance `var_nrl`, standard deviation `std_nrl`,
raw grid mode `best_nrl`, and peak `phasing_score` from a single spectrogram column `spec_col`.
Restricts the centroid and width calculation to `[best_nrl - lobe_half_width, best_nrl + lobe_half_width]`
so distant secondary harmonics never pull the estimate into a valley between modes, and inflates
`std_nrl` when a competing mode outside the lobe approaches `phasing_score`.
"""
function spectral_nrl_moments(
    spec_col::AbstractVector{Float64},
    periods::AbstractVector{Float64};
    power::Real = 2.0,
    lobe_half_width::Real = 15.0
)
    n_p = length(periods)
    pwr = Float64(power)
    half_w = Float64(lobe_half_width)

    best_score = -Inf
    best_p = NaN
    @inbounds for i in 1:n_p
        s = spec_col[i]
        if isfinite(s) && s > best_score
            best_score = s
            best_p = periods[i]
        end
    end

    if !isfinite(best_score) || best_score <= 0.0
        return (; expected_nrl=NaN, var_nrl=NaN, std_nrl=NaN, best_nrl=NaN, phasing_score=best_score)
    end

    # Find local lobe baseline and strongest competing peak outside the lobe
    lobe_min = Inf
    comp_score = 0.0
    @inbounds for i in 1:n_p
        s = spec_col[i]
        isfinite(s) || continue
        if abs(periods[i] - best_p) <= half_w
            if s < lobe_min
                lobe_min = s
            end
        else
            if s > comp_score
                comp_score = s
            end
        end
    end
    base = max(0.0, isfinite(lobe_min) ? lobe_min : 0.0)

    w_sum = 0.0
    wp_sum = 0.0
    @inbounds for i in 1:n_p
        p = periods[i]
        if abs(p - best_p) <= half_w
            s = spec_col[i] - base
            if isfinite(s) && s > 0.0
                w = pwr == 2.0 ? (s * s) : (pwr == 1.0 ? s : s^pwr)
                w_sum += w
                wp_sum += w * p
            end
        end
    end

    if w_sum <= 1e-16
        return (; expected_nrl=best_p, var_nrl=half_w * half_w, std_nrl=half_w, best_nrl=best_p, phasing_score=best_score)
    end

    mu = wp_sum / w_sum
    var_acc = 0.0
    @inbounds for i in 1:n_p
        p = periods[i]
        if abs(p - best_p) <= half_w
            s = spec_col[i] - base
            if isfinite(s) && s > 0.0
                w = pwr == 2.0 ? (s * s) : (pwr == 1.0 ? s : s^pwr)
                d = p - mu
                var_acc += w * (d * d)
            end
        end
    end
    std_lobe = max(1.5, sqrt(var_acc / w_sum))

    # Inflate uncertainty if a competing peak outside the lobe rivals best_score
    comp_ratio = clamp(comp_score / max(1e-12, best_score), 0.0, 0.97)
    std_eff = min(30.0, std_lobe / sqrt(1.0 - comp_ratio * comp_ratio))
    var_eff = std_eff * std_eff

    return (; expected_nrl=mu, var_nrl=var_eff, std_nrl=std_eff, best_nrl=best_p, phasing_score=best_score)
end

@inline function _median3(a::Float64, b::Float64, c::Float64)
    if a > b
        a, b = b, a
    end
    if b > c
        b = max(a, c)
    end
    return b
end

"""
    smooth_mode_trajectory!(mode_nrl, std_nrl, phasing_score; despike=true, max_jump_bp=15.0, smooth_bw=0.0)

Stabilizes a 1D mode NRL trajectory along a read:
1. `despike = true`: Parameter-free 3-point median outlier filter that removes isolated 1-step mode flips
   exceeding `max_jump_bp` (including single-point endpoint spikes) without blurring multi-step transitions.
2. `smooth_bw > 0.0`: Optional score- and precision-weighted Gaussian kernel smoother with bandwidth
   `smooth_bw` (in window steps). Setting `smooth_bw = 0.0` (default) disables kernel smoothing.
"""
function smooth_mode_trajectory!(
    mode_nrl::AbstractVector{Float64},
    std_nrl::AbstractVector{Float64},
    phasing_score::AbstractVector{Float64};
    despike::Bool = true,
    max_jump_bp::Real = 15.0,
    smooth_bw::Real = 0.0
)
    n = length(mode_nrl)
    n <= 1 && return mode_nrl
    jump_lim = Float64(max_jump_bp)

    if despike && n >= 3
        orig = copy(mode_nrl)
        @inbounds for i in 2:(n - 1)
            a, b, c = orig[i - 1], orig[i], orig[i + 1]
            if isfinite(a) && isfinite(b) && isfinite(c)
                m = _median3(a, b, c)
                if abs(b - m) > jump_lim
                    mode_nrl[i] = m
                end
            end
        end
        # Endpoint 1-step spike clamp
        if isfinite(mode_nrl[1]) && isfinite(mode_nrl[2]) && isfinite(mode_nrl[3])
            if abs(mode_nrl[1] - mode_nrl[2]) > jump_lim && abs(mode_nrl[2] - mode_nrl[3]) <= jump_lim
                mode_nrl[1] = mode_nrl[2]
            end
        end
        if isfinite(mode_nrl[n]) && isfinite(mode_nrl[n - 1]) && isfinite(mode_nrl[n - 2])
            if abs(mode_nrl[n] - mode_nrl[n - 1]) > jump_lim && abs(mode_nrl[n - 1] - mode_nrl[n - 2]) <= jump_lim
                mode_nrl[n] = mode_nrl[n - 1]
            end
        end
    end

    bw = Float64(smooth_bw)
    if bw > 0.05
        src = copy(mode_nrl)
        half_span = max(1, ceil(Int, 3.0 * bw))
        inv_2bw2 = 0.5 / (bw * bw)
        @inbounds for i in 1:n
            isfinite(src[i]) || continue
            j_min = max(1, i - half_span)
            j_max = min(n, i + half_span)
            w_sum = 0.0
            wy_sum = 0.0
            for j in j_min:j_max
                yj = src[j]
                isfinite(yj) || continue
                sc = isfinite(phasing_score[j]) ? max(1e-4, phasing_score[j]) : 1e-4
                sd = isfinite(std_nrl[j]) ? max(2.0, std_nrl[j]) : 15.0
                d = Float64(i - j)
                w = exp(-(d * d) * inv_2bw2) * (sc * sc) / (sd * sd)
                w_sum += w
                wy_sum += w * yj
            end
            if w_sum > 0.0
                mode_nrl[i] = wy_sum / w_sum
            end
        end
    end

    return mode_nrl
end

"""
    spectral_nrl_moments(spec::AbstractMatrix{Float64}, periods::AbstractVector{Float64}; power::Real=2.0, lobe_half_width::Real=15.0, despike::Bool=true, smooth_bw::Real=0.0)

Computes `expected_nrl` (local-lobe mode), `var_nrl`, `std_nrl`, `best_nrl` (raw grid argmax),
and `phasing_score` vectors across all window columns of a 2D spectrogram matrix `spec` (`n_periods × n_windows`).
"""
function spectral_nrl_moments(
    spec::AbstractMatrix{Float64},
    periods::AbstractVector{Float64};
    power::Real = 2.0,
    lobe_half_width::Real = 15.0,
    despike::Bool = true,
    smooth_bw::Real = 0.0
)
    n_win = size(spec, 2)
    expected_nrl  = Vector{Float64}(undef, n_win)
    var_nrl       = Vector{Float64}(undef, n_win)
    std_nrl       = Vector{Float64}(undef, n_win)
    best_nrl      = Vector{Float64}(undef, n_win)
    phasing_score = Vector{Float64}(undef, n_win)

    @inbounds for w in 1:n_win
        m = spectral_nrl_moments(view(spec, :, w), periods; power=power, lobe_half_width=lobe_half_width)
        expected_nrl[w]  = m.expected_nrl
        var_nrl[w]       = m.var_nrl
        std_nrl[w]       = m.std_nrl
        best_nrl[w]      = m.best_nrl
        phasing_score[w] = m.phasing_score
    end

    smooth_mode_trajectory!(expected_nrl, std_nrl, phasing_score; despike=despike, max_jump_bp=lobe_half_width, smooth_bw=smooth_bw)

    return (; expected_nrl, var_nrl, std_nrl, best_nrl, phasing_score)
end

"""
    sliding_window_autocor(sig::AbstractVector{Float64}, max_lag_bins::Int; win_size::Int=1000, step::Int=25, kernel::Symbol=:tricube, min_active_bins::Int=4)

Standalone sliding-window autocorrelation for notebook exploration.
Returns `(; pos, AC)` where `pos` are the window start bin indices and `AC` is `(max_lag_bins × length(pos))`.
"""
function sliding_window_autocor(
    sig::AbstractVector{Float64},
    max_lag_bins::Int;
    win_size::Int = 1000,
    step::Int = 25,
    kernel::Symbol = :tricube,
    min_active_bins::Int = 4
)
    n = length(sig)
    pos = 1:step:max(1, n - win_size + 1)
    n_win = n >= win_size ? length(pos) : 0
    AC = fill(NaN, max_lag_bins, n_win)
    n_win == 0 && return (; pos = 1:step:0, AC)

    win_buf = VectorBuffer{Float64}(win_size)
    weights = VectorBuffer{Float64}(win_size)
    _fill_window_weights!(weights, win_size, kernel)

    for (k, i) in enumerate(pos)
        window = @view sig[i:(i + win_size - 1)]
        _local_weighted_autocor!(view(AC, :, k), win_buf, window, weights, max_lag_bins; min_active_bins=min_active_bins)
    end
    return (; pos, AC)
end

"""
    local_nrl_scan(read::ModAllFireRead; kwargs...) -> LocalNRLReadResult

Computes a sliding-window local autocorrelation and cosine matched-filter NRL moments
(`best_nrl`, `expected_nrl`, `var_nrl`, `std_nrl`, `phasing_score`) along a single `ModAllFireRead`.

# Keyword Arguments
- `loc::Union{Nothing, UnitRange{Int}} = nothing`: Genomic interval to scan (defaults to the read span).
- `feature::Symbol = :fire`: Feature channel (`:fire`, `:mod_6mA`, `:fire_elem`, `:linker`, `:nuc`, `:mod_5mC`).
- `dx::Int = 2`: Spatial binning resolution in bp.
- `window_bp::Int = 4000`: Local sliding window width in bp.
- `step_bp::Int = 200`: Step size in bp between adjacent window centers.
- `max_lag_bp::Int = 1200`: Maximum autocorrelation lag in bp (~6 nucleosome repeats).
- `min_nrl::Real = 140.0`, `max_nrl::Real = 240.0`, `nrl_step::Real = 1.0`: Candidate NRL period grid (bp).
- `kernel::Symbol = :tricube`: Spatial window taper (`:tricube`, `:hann`, `:boxcar`, `:gaussian`).
- `weight_fire::Float64 = 1.0`, `weight_linker::Float64 = 1.0`, `weight_nuc::Float64 = 0.0`: Feature weights.
- `power::Real = 2.0`: Exponent on positive spectral energy `max(0, S(P, x) - base)^power` within the mode lobe.
- `lobe_half_width::Real = 15.0`: Half-width (bp) around the mode used for local centroid and local uncertainty.
- `despike::Bool = true`: Applies a 3-point median outlier filter to remove isolated 1-step mode spikes.
- `smooth_bw::Real = 0.0`: Bandwidth (in window steps) for score-weighted Gaussian smoothing along the read (`0.0` = no kernel smoothing).
- `save_matrices::Bool = true`: Set `false` for the fast path (skips allocating 2D `spectrogram` and `autocor_matrix`).
"""
function local_nrl_scan(
    read::ModAllFireRead;
    loc::Union{Nothing, UnitRange{Int}} = nothing,
    read_index::Int = 1,
    feature::Symbol = :mod_6mA,
    dx::Int = 2,
    window_bp::Int = 4000,
    step_bp::Int = 200,
    min_lag_bp::Int = 70,
    max_lag_bp::Int = 1200,
    lag_decay_bp::Real = 500.0,
    min_nrl::Real = 140.0,
    max_nrl::Real = 240.0,
    nrl_step::Real = 1.0,
    kernel::Symbol = :tricube,
    weight_fire::Real = 1.0,
    weight_linker::Real = 1.0,
    weight_nuc::Real = 0.0,
    weight_mod::Real = 1.0,
    power::Real = 2.0,
    lobe_half_width::Real = 15.0,
    despike::Bool = true,
    smooth_bw::Real = 0.0,
    min_coverage_frac::Float64 = 0.50,
    min_active_bins::Int = 6,
    save_matrices::Bool = true,
    workspace::Union{Nothing, LocalNRLWorkspace} = nothing
)
    ws = isnothing(workspace) ? LocalNRLWorkspace(;
        dx=dx, min_lag_bp=min_lag_bp, max_lag_bp=max_lag_bp, lag_decay_bp=lag_decay_bp,
        min_nrl=min_nrl, max_nrl=max_nrl, nrl_step=nrl_step
    ) : workspace

    half_win_bp = window_bp ÷ 2
    edge_pad_bp = min(half_win_bp, 1000)
    target_loc = isnothing(loc) ? ((read.lp + edge_pad_bp):(read.rp - edge_pad_bp)) : loc
    if last(target_loc) < first(target_loc)
        target_loc = read.lp:read.rp
    end

    ext_start = max(read.lp, first(target_loc) - half_win_bp)
    ext_stop  = min(read.rp, last(target_loc) + half_win_bp)
    ext_span  = ext_start:ext_stop

    centers   = collect(first(target_loc):step_bp:last(target_loc))
    n_windows = length(centers)
    n_periods = length(ws.periods)
    n_lags    = length(ws.lags_bp)

    expected_nrl_vec = fill(NaN, n_windows)
    var_nrl_vec      = fill(NaN, n_windows)
    std_nrl_vec      = fill(NaN, n_windows)
    best_nrl_vec     = fill(NaN, n_windows)
    phasing_vec      = fill(NaN, n_windows)
    spectrogram      = save_matrices ? fill(NaN, n_periods, n_windows) : Matrix{Float64}(undef, 0, 0)
    autocor_matrix   = save_matrices ? fill(NaN, n_lags, n_windows)    : Matrix{Float64}(undef, 0, 0)

    min_ov_bp = max(600, min(2000, round(Int, min_coverage_frac * window_bp)))
    if length(ext_span) < min_ov_bp || n_windows == 0
        return LocalNRLReadResult(
            read_index, read.chrom, read.lp, read.rp, read.strand, read.haplotype, read.label,
            feature, dx, window_bp, step_bp, centers, copy(ws.periods), copy(ws.lags_bp),
            expected_nrl_vec, var_nrl_vec, std_nrl_vec, best_nrl_vec, phasing_vec,
            spectrogram, autocor_matrix
        )
    end

    n_bins = extract_read_signal!(
        ws.raw_1bp, ws.binned, read, ext_span;
        feature=feature, dx=dx,
        weight_fire=Float64(weight_fire),
        weight_linker=Float64(weight_linker),
        weight_nuc=Float64(weight_nuc),
        weight_mod=Float64(weight_mod)
    )
    binned_data = @view ws.binned.data[1:n_bins]

    w_bins_target = max(ws.max_lag_bins + 4, cld(window_bp, dx))
    _fill_window_weights!(ws.weights, w_bins_target, kernel)

    @inbounds for (w_idx, c_pos) in enumerate(centers)
        win_start_bp = c_pos - half_win_bp
        win_stop_bp  = win_start_bp + window_bp - 1

        ov_start = max(read.lp, win_start_bp)
        ov_stop  = min(read.rp, win_stop_bp)
        (ov_stop - ov_start + 1 < min_ov_bp) && continue

        b1 = cld(max(1, ov_start - ext_start + 1), dx)
        b2 = min(n_bins, cld(ov_stop - ext_start + 1, dx))
        actual_w_bins = b2 - b1 + 1
        local_max_lag = min(ws.max_lag_bins, actual_w_bins - 4)
        (local_max_lag <= ws.min_lag_bin + 10) && continue

        if actual_w_bins != length(ws.weights)
            _fill_window_weights!(ws.weights, actual_w_bins, kernel)
        end

        sig_view = @view binned_data[b1:b2]
        valid_ac = _local_weighted_autocor!(
            ws.ac_signal, ws.win_buf, sig_view, ws.weights, local_max_lag;
            min_active_bins=min_active_bins
        )
        if actual_w_bins != w_bins_target
            _fill_window_weights!(ws.weights, w_bins_target, kernel)
        end
        valid_ac || continue

        _detrend_ac!(ws.detrended, ws.ac_signal, ws.detrend_half_w, ws.min_lag_bin, local_max_lag)

        # Fast BLAS matrix-vector multiply: spec_buf = cos_table * detrended
        mul!(ws.spec_buf, ws.cos_table, ws.detrended)

        if save_matrices
            for l in 1:n_lags
                autocor_matrix[l, w_idx] = ws.detrended[l]
            end
            for p_idx in 1:n_periods
                spectrogram[p_idx, w_idx] = ws.spec_buf[p_idx]
            end
        end

        moments = spectral_nrl_moments(ws.spec_buf, ws.periods; power=power, lobe_half_width=lobe_half_width)
        expected_nrl_vec[w_idx] = moments.expected_nrl
        var_nrl_vec[w_idx]      = moments.var_nrl
        std_nrl_vec[w_idx]      = moments.std_nrl
        best_nrl_vec[w_idx]     = moments.best_nrl
        phasing_vec[w_idx]      = moments.phasing_score
    end

    smooth_mode_trajectory!(
        expected_nrl_vec, std_nrl_vec, phasing_vec;
        despike=despike, max_jump_bp=lobe_half_width, smooth_bw=smooth_bw
    )

    return LocalNRLReadResult(
        read_index, read.chrom, read.lp, read.rp, read.strand, read.haplotype, read.label,
        feature, dx, window_bp, step_bp, centers, copy(ws.periods), copy(ws.lags_bp),
        expected_nrl_vec, var_nrl_vec, std_nrl_vec, best_nrl_vec, phasing_vec,
        spectrogram, autocor_matrix
    )
end

"""
    local_nrl_scan(reads::AbstractVector{ModAllFireRead}, loc::Union{Nothing, UnitRange{Int}}=nothing; save_matrices::Bool=false, kwargs...) -> LocalNRLCohortResult

Runs sliding-window local NRL analysis across a cohort of `ModAllFireRead` molecules.
By default uses the fast path (`save_matrices = false`), reusing a single `LocalNRLWorkspace`
without allocating per-read 2D spectrogram or autocorrelation matrices while accumulating the
population `mean_spectrogram` and per-read `expected_nrl`, `var_nrl`, `std_nrl`, `best_nrl`, and `phasing_score`.
"""
function local_nrl_scan(
    reads::AbstractVector{ModAllFireRead},
    loc::Union{Nothing, UnitRange{Int}} = nothing;
    feature::Symbol = :mod_6mA,
    dx::Int = 2,
    window_bp::Int = 4000,
    step_bp::Int = 200,
    min_lag_bp::Int = 70,
    max_lag_bp::Int = 1200,
    lag_decay_bp::Real = 500.0,
    min_nrl::Real = 140.0,
    max_nrl::Real = 240.0,
    nrl_step::Real = 1.0,
    kernel::Symbol = :tricube,
    weight_fire::Real = 1.0,
    weight_linker::Real = 1.0,
    weight_nuc::Real = 0.0,
    weight_mod::Real = 1.0,
    power::Real = 2.0,
    lobe_half_width::Real = 15.0,
    despike::Bool = true,
    smooth_bw::Real = 0.0,
    min_coverage_frac::Float64 = 0.50,
    min_active_bins::Int = 6,
    save_matrices::Bool = false
)
    isempty(reads) && throw(ArgumentError("Cannot run local_nrl_scan on an empty vector of reads."))

    resolved_loc = if !isnothing(loc)
        loc
    else
        min_lp = minimum(r -> r.lp, reads)
        max_rp = maximum(r -> r.rp, reads)
        half_w = min(window_bp ÷ 2, 1000)
        (min_lp + half_w < max_rp - half_w) ? ((min_lp + half_w):(max_rp - half_w)) : (min_lp:max_rp)
    end

    ws = LocalNRLWorkspace(;
        dx=dx, min_lag_bp=min_lag_bp, max_lag_bp=max_lag_bp, lag_decay_bp=lag_decay_bp,
        min_nrl=min_nrl, max_nrl=max_nrl, nrl_step=nrl_step,
        init_bp_capacity = length(resolved_loc) + 2 * window_bp + 1024
    )

    centers   = collect(first(resolved_loc):step_bp:last(resolved_loc))
    n_windows = length(centers)
    n_reads   = length(reads)
    n_periods = length(ws.periods)

    expected_mat  = fill(NaN, n_windows, n_reads)
    var_mat       = fill(NaN, n_windows, n_reads)
    std_mat       = fill(NaN, n_windows, n_reads)
    best_mat      = fill(NaN, n_windows, n_reads)
    phasing_mat   = fill(NaN, n_windows, n_reads)
    mean_spec     = zeros(Float64, n_periods, n_windows)
    spec_counts   = zeros(Int, n_windows)
    read_results  = Vector{LocalNRLReadResult}(undef, n_reads)

    for (r_idx, r) in enumerate(reads)
        res = local_nrl_scan(
            r;
            loc=resolved_loc,
            read_index=r_idx,
            feature=feature,
            dx=dx,
            window_bp=window_bp,
            step_bp=step_bp,
            min_lag_bp=min_lag_bp,
            max_lag_bp=max_lag_bp,
            lag_decay_bp=lag_decay_bp,
            min_nrl=min_nrl,
            max_nrl=max_nrl,
            nrl_step=nrl_step,
            kernel=kernel,
            weight_fire=weight_fire,
            weight_linker=weight_linker,
            weight_nuc=weight_nuc,
            weight_mod=weight_mod,
            power=power,
            lobe_half_width=lobe_half_width,
            despike=despike,
            smooth_bw=smooth_bw,
            min_coverage_frac=min_coverage_frac,
            min_active_bins=min_active_bins,
            save_matrices=save_matrices,
            workspace=ws
        )
        read_results[r_idx] = res

        @inbounds for w in 1:n_windows
            expected_mat[w, r_idx] = res.expected_nrl[w]
            var_mat[w, r_idx]      = res.var_nrl[w]
            std_mat[w, r_idx]      = res.std_nrl[w]
            best_mat[w, r_idx]     = res.best_nrl[w]
            phasing_mat[w, r_idx]  = res.phasing_score[w]

            if save_matrices && isfinite(res.phasing_score[w])
                spec_counts[w] += 1
                for p in 1:n_periods
                    mean_spec[p, w] += res.spectrogram[p, w]
                end
            end
        end
    end

    @inbounds for w in 1:n_windows
        if spec_counts[w] > 0
            inv_c = 1.0 / spec_counts[w]
            for p in 1:n_periods
                mean_spec[p, w] *= inv_c
            end
        else
            for p in 1:n_periods
                mean_spec[p, w] = NaN
            end
        end
    end

    return LocalNRLCohortResult(
        resolved_loc, feature, dx, window_bp, step_bp, centers,
        copy(ws.periods), copy(ws.lags_bp),
        expected_mat, var_mat, std_mat, best_mat, phasing_mat,
        mean_spec, read_results
    )
end

"""
    filter_nrl_cohort(cohort::LocalNRLCohortResult, reads::AbstractVector{ModAllFireRead}; kwargs...)

Filters a `LocalNRLCohortResult` and its corresponding `reads` vector outside of plotting:
1. Masks individual windows with `phasing_score < min_phasing_score` or `std_nrl > max_std_nrl` to `NaN`
   in the returned `LocalNRLCohortResult`.
2. Retains only reads that have at least `min_valid_windows` valid (finite) NRL windows spanning at least
   `min_valid_bp` base pairs (and at least `min_valid_frac` of the read's overlapped windows).
3. Returns `(; cohort = filtered_cohort, reads = filtered_reads, keep = keep_indices)` (which can be
   destructured directly as `fcohort, freads, keep = filter_nrl_cohort(cohort, reads; ...)`).
"""
function filter_nrl_cohort(
    cohort::LocalNRLCohortResult,
    reads::AbstractVector{ModAllFireRead};
    min_phasing_score::Real = 0.001,
    max_std_nrl::Real = 18.0,
    min_valid_windows::Int = 3,
    min_valid_bp::Int = 600,
    min_valid_frac::Real = 0.0
)
    n_win, n_reads = size(cohort.expected_nrl)
    length(reads) == n_reads || throw(DimensionMismatch("length(reads) ($(length(reads))) must match cohort reads ($n_reads)"))

    min_sc = Float64(min_phasing_score)
    max_sd = Float64(max_std_nrl)
    min_fr = Float64(min_valid_frac)
    step_bp = cohort.step_bp
    centers = cohort.centers
    loc_first = first(cohort.loc)
    loc_last  = last(cohort.loc)

    exp_clean  = copy(cohort.expected_nrl)
    var_clean  = copy(cohort.var_nrl)
    std_clean  = copy(cohort.std_nrl)
    best_clean = copy(cohort.best_nrl)
    sc_clean   = copy(cohort.phasing_score)

    keep = Int[]
    sizehint!(keep, n_reads)

    @inbounds for r in 1:n_reads
        rd = reads[r]
        n_valid = 0
        n_ov    = 0
        first_w = 0
        last_w  = 0

        for w in 1:n_win
            c_bp = centers[w]
            if rd.lp <= c_bp <= rd.rp
                n_ov += 1
            end
            val = exp_clean[w, r]
            sc  = sc_clean[w, r]
            sd  = std_clean[w, r]
            if isfinite(val) && isfinite(sc) && sc >= min_sc && isfinite(sd) && sd <= max_sd
                n_valid += 1
                first_w == 0 && (first_w = w)
                last_w = w
            else
                exp_clean[w, r]  = NaN
                var_clean[w, r]  = NaN
                std_clean[w, r]  = NaN
                best_clean[w, r] = NaN
            end
        end

        valid_span_bp = first_w > 0 ? ((last_w - first_w + 1) * step_bp) : 0
        ov_ok = (n_ov == 0) ? false : ((n_valid / n_ov) >= min_fr)
        if n_valid >= min_valid_windows && valid_span_bp >= min_valid_bp && ov_ok
            push!(keep, r)
        end
    end

    sub_results = LocalNRLReadResult[cohort.read_results[r] for r in keep]
    filtered_cohort = LocalNRLCohortResult(
        cohort.loc,
        cohort.feature,
        cohort.dx,
        cohort.window_bp,
        cohort.step_bp,
        copy(cohort.centers),
        copy(cohort.periods),
        copy(cohort.lags_bp),
        exp_clean[:, keep],
        var_clean[:, keep],
        std_clean[:, keep],
        best_clean[:, keep],
        sc_clean[:, keep],
        copy(cohort.mean_spectrogram),
        sub_results
    )
    filtered_reads = reads[keep]

    return (; cohort = filtered_cohort, reads = filtered_reads, keep = keep)
end

"""
    assignlevels(cohort::LocalNRLCohortResult, firereads::AbstractVector{ModAllFireRead}; haplotype=false, strand=false)

Packs reads into horizontal display levels based on their active (non-NaN) NRL window span inside `cohort`
(falling back to `fr.lp:fr.rp` clipped to `cohort.loc` if needed), eliminating horizontal whitespace gaps
caused by unphased read tails.
"""
function assignlevels(cohort::LocalNRLCohortResult, firereads::AbstractVector{ModAllFireRead}; haplotype=false, strand=false)
    n_win, n_reads = size(cohort.expected_nrl)
    centers = cohort.centers
    half_step = cohort.step_bp ÷ 2
    loc_first = first(cohort.loc)
    loc_last  = last(cohort.loc)

    active_spans = Vector{UnitRange{Int}}(undef, length(firereads))
    @inbounds for (r_idx, fr) in enumerate(firereads)
        first_w = 0
        last_w  = 0
        if r_idx <= n_reads
            for w in 1:n_win
                if isfinite(cohort.expected_nrl[w, r_idx])
                    first_w == 0 && (first_w = w)
                    last_w = w
                end
            end
        end
        if first_w > 0
            s = max(loc_first, centers[first_w] - half_step)
            e = min(loc_last,  centers[last_w]  + half_step)
            active_spans[r_idx] = s:max(s, e)
        else
            s = max(loc_first, fr.lp)
            e = min(loc_last,  fr.rp)
            active_spans[r_idx] = s:max(s, e)
        end
    end

    leveldata = IntervalLevels()
    if haplotype && strand
        return [getlevel(active_spans[i], leveldata, hapstrandkey(firereads[i])) for i in eachindex(firereads)]
    elseif haplotype
        return [getlevel(active_spans[i], leveldata, firereads[i].haplotype) for i in eachindex(firereads)]
    elseif strand
        return [getlevel(active_spans[i], leveldata, firereads[i].strand) for i in eachindex(firereads)]
    else
        return [getlevel(active_spans[i], leveldata) for i in eachindex(firereads)]
    end
end


####### VISUALIZATION SUITE FOR LOCAL NRL & 2D SPECTROGRAMS #######

"""
    plot_read_local_nrl(res::LocalNRLReadResult, read::Union{Nothing, ModAllFireRead}=nothing; show_autocor=true, show_expected=false, show_band=false, colormap=:viridis, f=...)
    plot_read_local_nrl(cohort::LocalNRLCohortResult, read_idx::Int, reads::Union{Nothing, AbstractVector{ModAllFireRead}}=nothing; kwargs...)

Visualizes the local sliding-window NRL architecture of a single DNA molecule:
1. **Top Track**: Single-molecule footprint & 6mA calls (nucleosomes in grey, linkers in blue, FIRE elements in red, 6mA calls as ticks).
2. **2D Local NRL Spectrogram**: Continuous cosine matched-filter power across candidate NRL periods (`140:240 bp`), overlaid with a bright mode trajectory (`best_nrl`, cyan) and optionally `expected_nrl` / `±1 SD`.
3. **Phasing Score & Uncertainty Track**: Local peak `phasing_score` along the read.
4. **Bottom Panel (Optional)**: 2D local detrended autocorrelation `Ã(x, lag)` overlaid with `1×` and `2×` `best_nrl`.
"""
function plot_read_local_nrl(
    res::LocalNRLReadResult,
    read::Union{Nothing, ModAllFireRead} = nothing;
    show_autocor::Bool = !isempty(res.autocor_matrix),
    show_raw_mode::Bool = true,
    show_band::Bool = true,
    colormap = :viridis,
    f = Figure(size = (1200, show_autocor ? 850 : 620)), 
    axiscol=1,
)
    isempty(res.centers) && return f
    x_min = isnothing(read) ? first(res.centers) : min(read.lp, first(res.centers))
    x_max = isnothing(read) ? last(res.centers) : max(read.rp, last(res.centers))
    row_idx = 1

    # 1. Single-Molecule Footprint + 6mA Track
    ax_track = nothing
    if !isnothing(read)
        ax_track = Axis(
            f[row_idx, axiscol],
            title = "Read #$(res.read_index) ($(res.chrom):$(read.lp)-$(read.rp), strand=$(read.strand ? '+' : '-'), hap=$(read.haplotype)) — Feature: :$(res.feature) (window=$(res.window_bp) bp, step=$(res.step_bp) bp, dx=$(res.dx) bp)",
            ylabel = "Molecule",
            yticks = ([], []),
            xticklabelsvisible = false,
            xgridvisible = false,
            ygridvisible = false
        )
        fireplot(res.chrom, x_min:x_max, [read], [1]; f=f, ax=ax_track, ymax=2, showlegend=false)
        if !isempty(read.mods_6mA)
            m6 = [p for p in read.mods_6mA if x_min <= p <= x_max]
            !isempty(m6) && scatter!(ax_track, m6, fill(1.75, length(m6)), marker=:vline, markersize=8, color=(:navy, 0.75))
        end
        ylims!(ax_track, 2.1, 0.3)
        xlims!(ax_track, x_min, x_max)
        rowsize!(f.layout, row_idx, Fixed(75))
        row_idx += 1
    end

    # 2. 2D Local NRL Spectrogram + Local-Lobe Mode ± Uncertainty
    spec_title = isnothing(read) ?
        "Read #$(res.read_index) Local NRL (Feature :$(res.feature), window=$(res.window_bp) bp, step=$(res.step_bp) bp, dx=$(res.dx) bp)" :
        "2D Local NRL Spectrogram & Local-Lobe Mode ± 1 SD"
    ax_spec = Axis(
        f[row_idx, axiscol],
        title = spec_title,
        ylabel = "NRL (bp)",
        xticklabelsvisible = false,
        xgridvisible = false,
        ygridvisible = false
    )
    if !isempty(res.spectrogram)
        hm_spec = heatmap!(ax_spec, res.centers, res.periods, res.spectrogram', colormap=colormap)
        Colorbar(f[row_idx, axiscol+1], hm_spec, label = "Spectral Power")
    end

    if show_band
        lines!(ax_spec, res.centers, res.expected_nrl .+ res.std_nrl, color=(:white, 0.65), linestyle=:dash, linewidth=1.3, label="Mode ± 1 SD (σ_mode)")
        lines!(ax_spec, res.centers, res.expected_nrl .- res.std_nrl, color=(:white, 0.65), linestyle=:dash, linewidth=1.3)
    end
    if show_raw_mode
        lines!(ax_spec, res.centers, res.best_nrl, color=(:orange, 0.8), linestyle=:dot, linewidth=1.8, label="Raw argmax")
    end
    # Plot bright local-lobe mode trajectory with dark halo so it stands out against yellow/green peaks
    lines!(ax_spec, res.centers, res.expected_nrl, color=(:black, 0.55), linewidth=5.0)
    scatterlines!(ax_spec, res.centers, res.expected_nrl, color=:cyan, markercolor=:white, strokecolor=:cyan, strokewidth=1.5, markersize=6, linewidth=3.0, label="Local-Lobe Mode")
    axislegend(ax_spec, position=:rt, framevisible=true, backgroundcolor=(:black, 0.55), labelcolor=:white, labelsize=10)
    xlims!(ax_spec, x_min, x_max)
    ylims!(ax_spec, first(res.periods), last(res.periods))
    row_idx += 1

    # 3. Local Phasing Score Track
    has_ac_panel = show_autocor && !isempty(res.autocor_matrix)
    ax_score = Axis(
        f[row_idx, axiscol],
        ylabel = "Phasing Score",
        xlabel = has_ac_panel ? "" : "Genomic Position ($(res.chrom))",
        xticklabelsvisible = !has_ac_panel,
        xgridvisible = false,
        ygridvisible = false
    )
    band!(ax_score, res.centers, zeros(length(res.centers)), max.(0.0, replace(res.phasing_score, NaN => 0.0)), color=(:royalblue, 0.25))
    lines!(ax_score, res.centers, res.phasing_score, color=:royalblue, linewidth=2.0, label="Phasing Score")
    xlims!(ax_score, x_min, x_max)
    rowsize!(f.layout, row_idx, Fixed(105))
    row_idx += 1

    # 4. 2D Local Autocorrelation Heatmap (Position x Lag)
    ax_ac = nothing
    if has_ac_panel
        ax_ac = Axis(
            f[row_idx, axiscol],
            title = "Local Detrended Autocorrelation Ã(x, lag)",
            xlabel = "Genomic Position ($(res.chrom))",
            ylabel = "Lag τ (bp)",
            xgridvisible = false,
            ygridvisible = false
        )
        hm_ac = heatmap!(ax_ac, res.centers, res.lags_bp, res.autocor_matrix', colormap=:balance, colorrange=(-0.15, 0.15))
        Colorbar(f[row_idx, axiscol+1], hm_ac, label = "Detrended AC")
        lines!(ax_ac, res.centers, res.expected_nrl, color=:black, linewidth=2.2, linestyle=:dot)
        lines!(ax_ac, res.centers, 2.0 .* res.expected_nrl, color=(:black, 0.6), linewidth=1.6, linestyle=:dot)
        xlims!(ax_ac, x_min, x_max)
        ylims!(ax_ac, first(res.lags_bp), min(680.0, last(res.lags_bp)))
    end

    axes_to_link = Axis[ax_spec, ax_score]
    !isnothing(ax_track) && pushfirst!(axes_to_link, ax_track)
    !isnothing(ax_ac) && push!(axes_to_link, ax_ac)
    linkxaxes!(axes_to_link...)

    return f
end

function plot_read_local_nrl(
    cohort::LocalNRLCohortResult,
    read_idx::Int,
    reads::Union{Nothing, AbstractVector{ModAllFireRead}} = nothing;
    kwargs...
)
    rd = (!isnothing(reads) && 1 <= read_idx <= length(reads)) ? reads[read_idx] : nothing
    return plot_read_local_nrl(cohort.read_results[read_idx], rd; kwargs...)
end

"""
    plot_local_nrl_overview(cohort::LocalNRLCohortResult; order=1:length(cohort.read_results), metric=:best_nrl, nrl_colorrange=(165, 205), f=Figure(size=(1250, 760)))

Visualizes the local NRL landscape across a cohort of reads spanning `cohort.loc`:
1. **Top Panel**: Read-by-position heatmap of local NRL (`metric = :best_nrl` mode by default, or `:expected_nrl`).
2. **Bottom Panel**: Read-by-position heatmap of `phasing_score`.
"""
function plot_local_nrl_overview(
    cohort::LocalNRLCohortResult;
    order::AbstractVector{<:Integer} = 1:length(cohort.read_results),
    metric::Symbol = :best_nrl,
    nrl_colorrange::Tuple{Real, Real} = (165, 205),
    f = Figure(size = (1250, 760))
)
    n_windows, n_reads = size(cohort.best_nrl)
    (n_windows == 0 || n_reads == 0) && return f

    x_min = first(cohort.centers)
    x_max = last(cohort.centers)

    nrl_src = (metric === :expected_nrl) ? cohort.expected_nrl : cohort.best_nrl
    nrl_ord = nrl_src[:, order]
    score_ord = cohort.phasing_score[:, order]

    # 1. Single-Molecule Local NRL Heatmap
    ax_nrl = Axis(
        f[1, 1],
        title = "Single-Molecule Local NRL ($(metric), Feature :$(cohort.feature), window=$(cohort.window_bp) bp, step=$(cohort.step_bp) bp, dx=$(cohort.dx) bp)",
        ylabel = "Reads (n=$(length(order)))",
        xticklabelsvisible = false,
        xgridvisible = false,
        ygridvisible = false,
        backgroundcolor = :grey92
    )
    hm_nrl = heatmap!(
        ax_nrl, cohort.centers, 1:length(order), nrl_ord,
        colormap = :turbo, colorrange = nrl_colorrange, nan_color = (:grey90, 0.5)
    )
    Colorbar(f[1, 2], hm_nrl, label = "Local NRL (bp)")
    ylims!(ax_nrl, length(order) + 0.5, 0.5)
    xlims!(ax_nrl, x_min, x_max)

    # 2. Single-Molecule Phasing Score Heatmap
    ax_score = Axis(
        f[2, 1],
        title = "Single-Molecule Local Phasing Score",
        xlabel = "Genomic Coordinate",
        ylabel = "Reads (n=$(length(order)))",
        xgridvisible = false,
        ygridvisible = false
    )
    hm_score = heatmap!(
        ax_score, cohort.centers, 1:length(order), score_ord,
        colormap = :magma, colorrange = (0.0, 0.10), nan_color = :grey90
    )
    Colorbar(f[2, 2], hm_score, label = "Phasing Score")
    ylims!(ax_score, length(order) + 0.5, 0.5)
    xlims!(ax_score, x_min, x_max)

    linkxaxes!(ax_nrl, ax_score)
    return f
end

"""
    nrl_stark_colormap()

High-contrast diverging colormap for local NRL tracks:
keeps `< 175 bp` in deep black/charcoal, concentrates the neutral white pivot tightly
in the middle (`~180 bp`), and saturates `> 186 bp` rapidly into rich dark-orange/amber.
"""
nrl_stark_colormap() = cgrad([:black, :grey15, :grey95, :darkorange2, :orange], [0.0, 0.36, 0.50, 0.64, 1.0])

"""
    firenrlplot(chrom, loc, readdata, leveldata=assignlevels(readdata); kwargs...)
    firenrlplot(cohort::LocalNRLCohortResult, readdata, leveldata=assignlevels(readdata); kwargs...)

Fast single-molecule track plot combining continuous local NRL heatmap ribbons with overlaid FIRE elements:
- Draws all read backbones in 1 batched `poly!` call (`bg_color`).
- Draws all local NRL window blocks across all reads in 1 batched `poly!` call mapped through `colormap` and `nrl_colorrange`.
- Draws all red FIRE elements (`q >= 0.9 * 255`) on top in 1 batched `poly!` call (`show_fire = true`).
"""
function firenrlplot(
    cohort::LocalNRLCohortResult,
    readdata::AbstractVector{ModAllFireRead},
    leveldata::AbstractVector{<:Real} = assignlevels(cohort, readdata);
    loc::UnitRange{Int} = cohort.loc,
    hap = nothing,
    strand = nothing,
    metric::Symbol = :expected_nrl,
    nrl_colorrange::Tuple{Real, Real} = (165.0, 200.0),
    colormap = nrl_stark_colormap(),
    min_phasing_score::Real = 0.0,
    max_std_nrl::Real = Inf,
    ribbon_height::Real = 0.90,
    fire_height::Real = 0.95,
    show_bg::Bool = true,
    show_fire::Bool = true,
    show_linker::Bool = false,
    fire_color = :red,
    linker_color = :dodgerblue,
    bg_color = :grey88,
    expand_fire::Real = 0.0,
    show_colorbar::Bool = true,
    colorbar_pos = (1, 2),
    colorbar_orientation::Symbol = :vertical,
    colorbar_label::AbstractString = "Local NRL (bp)",
    colorbar_width::Union{Nothing, Real} = nothing,
    colorbar_height::Union{Nothing, Real} = nothing,
    colorbar_kwargs = (;),
    rasterize::Bool = false,
    f = Figure(size = (1400, 650)),
    axv::Int = 1,
    axh::Int = 1,
    ax = Axis(f[axv, axh], xgridvisible = false, ygridvisible = false),
    ymax = isempty(leveldata) ? 1 : maximum(leveldata)
)
    n_reads_total = length(readdata)
    if n_reads_total == 0
        hidespines!(ax, :l, :t, :r, :b)
        xlims!(ax, first(loc), last(loc))
        return f
    end

    nrl_mat   = (metric === :best_nrl) ? cohort.best_nrl : cohort.expected_nrl
    std_mat   = cohort.std_nrl
    score_mat = cohort.phasing_score
    centers   = cohort.centers
    n_win     = length(centers)
    step_bp   = cohort.step_bp
    # Slight 2% horizontal overlap prevents sub-pixel anti-aliasing seams between adjacent blocks
    half_step = 0.52f0 * Float32(step_bp)

    loc_first = first(loc)
    loc_last  = last(loc)
    min_score = Float64(min_phasing_score)
    max_sd    = Float64(max_std_nrl)
    exp_f     = Float32(expand_fire)

    bg_rects     = Vector{Rect2f}()
    nrl_rects    = Vector{Rect2f}()
    nrl_vals     = Vector{Float32}()
    linker_rects = Vector{Rect2f}()
    fire_rects   = Vector{Rect2f}()

    sizehint!(bg_rects, n_reads_total)
    sizehint!(nrl_rects, n_reads_total * max(1, n_win))
    sizehint!(nrl_vals, n_reads_total * max(1, n_win))
    show_fire && sizehint!(fire_rects, n_reads_total * 8)

    h_ribbon        = Float32(clamp(ribbon_height, 0.05, 1.05))
    y_ribbon_offset = 0.5f0 * (1.0f0 - h_ribbon)
    h_fire          = Float32(clamp(fire_height, 0.05, 1.05))
    y_fire_offset   = 0.5f0 * (1.0f0 - h_fire)

    @inbounds for r_idx in 1:n_reads_total
        fr = readdata[r_idx]
        (!isnothing(hap) && fr.haplotype != hap) && continue
        (!isnothing(strand) && fr.strand != strand) && continue

        lvl = Float32(leveldata[r_idx])
        y_rib = lvl + y_ribbon_offset

        # 1. Read backbone span clipped to loc
        r_start = max(fr.lp, loc_first)
        r_stop  = min(fr.rp, loc_last)
        if show_bg && r_stop > r_start
            push!(bg_rects, Rect2f(Float32(r_start), y_rib, Float32(r_stop - r_start), h_ribbon))
        end

        # 2. Local NRL window blocks along this read
        if r_idx <= size(nrl_mat, 2)
            for w in 1:n_win
                val = nrl_mat[w, r_idx]
                isfinite(val) || continue
                sc = score_mat[w, r_idx]
                (isfinite(sc) && sc >= min_score) || continue
                sd = std_mat[w, r_idx]
                (isfinite(sd) && sd <= max_sd) || continue

                c_bp = Float32(centers[w])
                x0 = max(Float32(r_start), c_bp - half_step)
                x1 = min(Float32(r_stop),  c_bp + half_step)
                if x1 > x0
                    push!(nrl_rects, Rect2f(x0, y_rib, x1 - x0, h_ribbon))
                    push!(nrl_vals, Float32(val))
                end
            end
        end

        # 3. Overlaid FIRE (and optional linker) elements
        if show_fire || show_linker
            y_f = lvl + y_fire_offset
            for (s, e, q) in fr.msps
                (e < loc_first || s > loc_last) && continue
                w_el = Float32(e - s)
                w_el <= 0.0f0 && continue
                if q >= 0.9 * 255
                    if show_fire
                        x_f = Float32(s) - w_el * exp_f
                        w_f = w_el * (1.0f0 + exp_f)
                        push!(fire_rects, Rect2f(x_f, y_f, w_f, h_fire))
                    end
                elseif show_linker
                    push!(linker_rects, Rect2f(Float32(s), y_f, w_el, h_fire))
                end
            end
        end
    end

    # Render in at most 3-4 batched poly! calls across the entire figure
    !isempty(bg_rects) && poly!(ax, bg_rects, color = bg_color, strokewidth = 0, rasterize = rasterize)

    if !isempty(nrl_rects)
        cr = (Float32(first(nrl_colorrange)), Float32(last(nrl_colorrange)))
        cg = cgrad(colormap)
        hm_poly = poly!(
            ax, nrl_rects,
            color = nrl_vals,
            colormap = colormap,
            colorrange = cr,
            lowclip = cg[1],
            highclip = cg[end],
            strokewidth = 0,
            rasterize = rasterize
        )
        if show_colorbar
            is_vert = (colorbar_orientation === :vertical)
            cb_kw = Dict{Symbol, Any}(:label => colorbar_label, :vertical => is_vert)
            !is_vert && (cb_kw[:flipaxis] = false)
            !isnothing(colorbar_width) && (cb_kw[:width] = colorbar_width)
            !isnothing(colorbar_height) && (cb_kw[:height] = colorbar_height)
            for (k_cb, v_cb) in pairs(colorbar_kwargs)
                cb_kw[k_cb] = v_cb
            end
            Colorbar(f[colorbar_pos...], hm_poly; cb_kw...)
        end
    end

    !isempty(linker_rects) && poly!(ax, linker_rects, color = linker_color, strokewidth = 0, rasterize = rasterize)
    !isempty(fire_rects)   && poly!(ax, fire_rects,   color = fire_color,   strokewidth = 0, rasterize = rasterize)

    hidespines!(ax, :l, :t, :r, :b)
    ylims!(ax, ymax + 1, 0)
    xlims!(ax, loc_first, loc_last)
    return f
end

function firenrlplot(
    chrom::AbstractString,
    loc::UnitRange{Int},
    readdata::AbstractVector{ModAllFireRead},
    leveldata::AbstractVector{<:Real} = assignlevels(readdata);
    feature::Symbol = :mod_6mA,
    dx::Int = 2,
    window_bp::Int = 4000,
    step_bp::Int = 200,
    min_lag_bp::Int = 70,
    max_lag_bp::Int = 1200,
    lag_decay_bp::Real = 500.0,
    kernel::Symbol = :tricube,
    lobe_half_width::Real = 15.0,
    despike::Bool = true,
    smooth_bw::Real = 0.0,
    min_active_bins::Int = 10,
    kwargs...
)
    if isempty(readdata)
        return firenrlplot(
            LocalNRLCohortResult(
                loc, feature, dx, window_bp, step_bp, Int[], Float64[], Float64[],
                Matrix{Float64}(undef, 0, 0), Matrix{Float64}(undef, 0, 0), Matrix{Float64}(undef, 0, 0),
                Matrix{Float64}(undef, 0, 0), Matrix{Float64}(undef, 0, 0), Matrix{Float64}(undef, 0, 0),
                LocalNRLReadResult[]
            ),
            readdata, leveldata; loc=loc, kwargs...
        )
    end
    cohort = local_nrl_scan(
        readdata, loc;
        feature=feature, dx=dx, window_bp=window_bp, step_bp=step_bp,
        min_lag_bp=min_lag_bp, max_lag_bp=max_lag_bp, lag_decay_bp=lag_decay_bp,
        kernel=kernel, lobe_half_width=lobe_half_width, despike=despike,
        smooth_bw=smooth_bw, min_active_bins=min_active_bins, save_matrices=false
    )
    return firenrlplot(cohort, readdata, leveldata; loc=loc, kwargs...)
end

"""
    meannrl(cohort::LocalNRLCohortResult;
            metric::Symbol = :expected_nrl,
            min_phasing_score::Real = 0.0,
            max_std_nrl::Real = Inf,
            min_reads::Int = 3,
            weight_by_score::Bool = false)
    meannrl(chrom::AbstractString, loc::UnitRange{Int}, reads::AbstractVector{ModAllFireRead}; kwargs...)

Computes the positional mean local NRL profile across reads at each window center `cohort.centers`.
Returns `(centers, mean_nrl, read_count, sem_nrl)` where:
- `centers::Vector{Float64}`: Genomic coordinates (bp) of the sliding window centers.
- `mean_nrl::Vector{Float64}`: Mean local NRL (bp) at each window center (`NaN` where `< min_reads` valid reads exist).
- `read_count::Vector{Int}`: Number of valid phased reads contributing at each window center.
- `sem_nrl::Vector{Float64}`: Standard error of the mean NRL at each window center.
"""
function meannrl(
    cohort::LocalNRLCohortResult;
    metric::Symbol = :expected_nrl,
    min_phasing_score::Real = 0.0,
    max_std_nrl::Real = Inf,
    min_reads::Int = 3,
    weight_by_score::Bool = false
)
    nrl_mat   = (metric === :best_nrl) ? cohort.best_nrl : cohort.expected_nrl
    std_mat   = cohort.std_nrl
    score_mat = cohort.phasing_score
    centers   = cohort.centers
    n_win, n_reads = size(nrl_mat)

    mean_nrl   = fill(NaN, n_win)
    sem_nrl    = fill(NaN, n_win)
    read_count = zeros(Int, n_win)

    min_sc = Float64(min_phasing_score)
    max_sd = Float64(max_std_nrl)

    @inbounds for w in 1:n_win
        sum_w   = 0.0
        sum_wx  = 0.0
        sum_wx2 = 0.0
        cnt     = 0
        for r in 1:n_reads
            val = nrl_mat[w, r]
            isfinite(val) || continue
            sc = score_mat[w, r]
            (isfinite(sc) && sc >= min_sc) || continue
            sd = std_mat[w, r]
            (isfinite(sd) && sd <= max_sd) || continue

            wt = weight_by_score ? max(sc, 1e-6) : 1.0
            sum_w   += wt
            sum_wx  += wt * val
            sum_wx2 += wt * val * val
            cnt     += 1
        end
        read_count[w] = cnt
        if cnt >= min_reads && sum_w > 0.0
            mu = sum_wx / sum_w
            mean_nrl[w] = mu
            if cnt >= 2
                var_s = max(0.0, (sum_wx2 / sum_w) - mu * mu) * (cnt / (cnt - 1))
                sem_nrl[w] = sqrt(var_s / cnt)
            else
                sem_nrl[w] = 0.0
            end
        end
    end

    return centers, mean_nrl, read_count, sem_nrl
end

function meannrl(
    chrom::AbstractString,
    loc::UnitRange{Int},
    reads::AbstractVector{ModAllFireRead};
    feature::Symbol = :mod_6mA,
    dx::Int = 2,
    window_bp::Int = 2000,
    step_bp::Int = 200,
    smooth_bw::Real = 1.2,
    metric::Symbol = :expected_nrl,
    min_phasing_score::Real = 0.0,
    max_std_nrl::Real = Inf,
    min_reads::Int = 3,
    weight_by_score::Bool = false,
    scan_kwargs...
)
    cohort = local_nrl_scan(
        reads, loc;
        feature=feature, dx=dx, window_bp=window_bp, step_bp=step_bp,
        smooth_bw=smooth_bw, save_matrices=false, scan_kwargs...
    )
    return meannrl(
        cohort;
        metric=metric, min_phasing_score=min_phasing_score,
        max_std_nrl=max_std_nrl, min_reads=min_reads,
        weight_by_score=weight_by_score
    )
end

"""
    meannrlplot(cohort::LocalNRLCohortResult; f = Figure(), ax = Axis(f[1, 1]), kwargs...)
    meannrlplot(chrom::AbstractString, loc::UnitRange{Int}, reads::AbstractVector{ModAllFireRead}; kwargs...)

Plots a positional mean local NRL summary track onto `ax` (analogous to `firerateplot`).
Supports `style = :lines` (mean trajectory with optional `±1 SEM` band) or `style = :barplot`
(bars anchored at `baseline`, optionally colored by `colormap` and `nrl_colorrange`).
"""
function meannrlplot(
    cohort::LocalNRLCohortResult;
    f = Figure(),
    ax = Axis(f[1, 1]),
    metric::Symbol = :expected_nrl,
    min_phasing_score::Real = 0.0,
    max_std_nrl::Real = Inf,
    min_reads::Int = 3,
    weight_by_score::Bool = false,
    style::Symbol = :lines,
    baseline::Real = 160.0,
    nrl_limits::Union{Nothing, Tuple{Real, Real}} = (165.0, 198.0),
    colormap = nothing,
    nrl_colorrange::Tuple{Real, Real} = (160.0, 200.0),
    color = :navy,
    linewidth::Real = 1.8,
    show_band::Bool = true,
    band_alpha::Real = 0.22,
    show_refline::Bool = false,
    refline_nrl::Real = 180.0
)
    centers, mn, _, sem = meannrl(
        cohort;
        metric=metric, min_phasing_score=min_phasing_score,
        max_std_nrl=max_std_nrl, min_reads=min_reads,
        weight_by_score=weight_by_score
    )

    if !isempty(centers) && any(isfinite, mn)
        if show_refline
            hlines!(ax, [Float64(refline_nrl)], color = (:grey50, 0.5), linestyle = :dash, linewidth = 0.8)
        end
        if style === :barplot || style === :bars
            if isnothing(colormap)
                barplot!(ax, centers, mn; fillto = Float64(baseline), gap = 0, color = color)
            else
                cr = (Float32(first(nrl_colorrange)), Float32(last(nrl_colorrange)))
                cg = cgrad(colormap)
                barplot!(
                    ax, centers, mn;
                    fillto = Float64(baseline), gap = 0,
                    color = mn, colormap = colormap, colorrange = cr,
                    lowclip = cg[1], highclip = cg[end]
                )
            end

        elseif style == :fillband
             cr = (Float32(first(nrl_colorrange)), Float32(last(nrl_colorrange)))
            band!(ax, centers, max.(mn, refline_nrl), refline_nrl, color=:orange)
            band!(ax, centers, min.(mn, refline_nrl), refline_nrl, color=:navy)
        else
            if show_band
                lo = mn .- sem
                hi = mn .+ sem
                band!(ax, centers, lo, hi, color = (color, Float64(band_alpha)))
            end
            if isnothing(colormap)
                lines!(ax, centers, mn, color = color, linewidth = linewidth)
            else
                cr = (Float32(first(nrl_colorrange)), Float32(last(nrl_colorrange)))
                lines!(ax, centers, mn, color = mn, colormap = colormap, colorrange = cr, linewidth = linewidth)
            end
        end
    end

    if !isnothing(nrl_limits)
        ylims!(ax, Float64(first(nrl_limits)), Float64(last(nrl_limits)))
    end
    xlims!(ax, first(cohort.loc), last(cohort.loc))
    return f
end

function meannrlplot(
    chrom::AbstractString,
    loc::UnitRange{Int},
    reads::AbstractVector{ModAllFireRead};
    f = Figure(),
    ax = Axis(f[1, 1]),
    feature::Symbol = :mod_6mA,
    dx::Int = 2,
    window_bp::Int = 2000,
    step_bp::Int = 200,
    smooth_bw::Real = 1.2,
    plot_kwargs...
)
    cohort = local_nrl_scan(
        reads, loc;
        feature=feature, dx=dx, window_bp=window_bp, step_bp=step_bp,
        smooth_bw=smooth_bw, save_matrices=false
    )
    return meannrlplot(cohort; f=f, ax=ax, plot_kwargs...)
end

# ============================================================================
# Closed-Cluster Nucleosome Phase Shift & Spatial Phasing Localization
# ============================================================================

"""
    _spatial_detrend!(detrended, signal, coords; detrend_bp=180.0, smooth_bp=25.0)

Detrends a 1D spatial cluster profile `signal` along `coords` by subtracting a local
moving average of width `detrend_bp` (~1 nucleosome repeat) and lightly smoothing
high-frequency single-base noise over `smooth_bp`.
"""
function _spatial_detrend!(
    detrended::AbstractVector{Float64},
    signal::AbstractVector{Float64},
    coords::AbstractVector{Float64};
    detrend_bp::Real = 180.0,
    smooth_bp::Real = 25.0
)
    n = length(signal)
    n == 0 && return detrended
    dx = n > 1 ? max(1.0, abs(coords[2] - coords[1])) : 1.0
    half_det = max(1, round(Int, 0.5 * Float64(detrend_bp) / dx))
    half_smo = max(0, round(Int, 0.5 * Float64(smooth_bp) / dx))

    tmp = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        lo = max(1, i - half_det)
        hi = min(n, i + half_det)
        s = 0.0
        cnt = 0
        for j in lo:hi
            v = signal[j]
            if isfinite(v)
                s += v
                cnt += 1
            end
        end
        mu = cnt > 0 ? (s / cnt) : 0.0
        tmp[i] = isfinite(signal[i]) ? (signal[i] - mu) : 0.0
    end

    if half_smo == 0
        copyto!(detrended, tmp)
        return detrended
    end

    @inbounds for i in 1:n
        lo = max(1, i - half_smo)
        hi = min(n, i + half_smo)
        sw = 0.0
        sv = 0.0
        for j in lo:hi
            u = abs(j - i) / (half_smo + 1.0)
            w = (1.0 - u^3)^3
            sw += w
            sv += w * tmp[j]
        end
        detrended[i] = sw > 0.0 ? (sv / sw) : tmp[i]
    end
    return detrended
end

"""
    _subwindow_centroid_nrl(sig, dx; min_nrl=145.0, max_nrl=235.0, min_lag_bp=70.0, max_lag_bp=600.0)

Estimates the spectral NRL and phasing score on a spatial sub-window of a cluster centroid
(e.g. Left half vs Right half of a ~1400 bp locus). Because a cluster centroid already averages
15-50 reads into a continuous wave, a 650-800 bp half-locus spans ~3.5-4 nucleosome repeats.
"""
function _subwindow_centroid_nrl(
    sig::AbstractVector{Float64},
    dx::Float64;
    min_nrl::Real = 145.0,
    max_nrl::Real = 235.0,
    min_lag_bp::Real = 70.0,
    max_lag_bp::Real = 550.0
)
    n = length(sig)
    max_lag_idx = min(n - 20, round(Int, Float64(max_lag_bp) / dx))
    min_lag_idx = max(1, round(Int, Float64(min_lag_bp) / dx))
    if max_lag_idx <= min_lag_idx + 5
        return (nrl = NaN, score = NaN)
    end

    # Compute normalized autocorrelation at lags 1:max_lag_idx
    mu = mean(sig)
    v0 = 0.0
    @inbounds for i in 1:n
        d = sig[i] - mu
        v0 += d * d
    end
    v0 /= n
    if v0 <= 1e-12
        return (nrl = NaN, score = NaN)
    end

    ac = zeros(Float64, max_lag_idx)
    lags = Float64[l * dx for l in 1:max_lag_idx]
    @inbounds for l in 1:max_lag_idx
        s = 0.0
        m = n - l
        for i in 1:m
            s += (sig[i] - mu) * (sig[i + l] - mu)
        end
        # Unbiased overlap normalization (capped by full-window variance v0)
        ac[l] = (s / m) / v0
    end

    # Detrend AC over ~160 bp moving average starting from min_lag_idx
    half_w = max(1, round(Int, 80.0 / dx))
    det_ac = zeros(Float64, max_lag_idx)
    @inbounds for i in min_lag_idx:max_lag_idx
        lo = max(min_lag_idx, i - half_w)
        hi = min(max_lag_idx, i + half_w)
        m_val = 0.0
        for j in lo:hi
            m_val += ac[j]
        end
        m_val /= (hi - lo + 1)
        det_ac[i] = (ac[i] - m_val) * exp(-lags[i] / 500.0)
    end

    # Matched cosine filter with local-lobe expectation
    nrl_grid = collect(Float64(min_nrl):1.0:Float64(max_nrl))
    scores = zeros(Float64, length(nrl_grid))
    n_active = max_lag_idx - min_lag_idx + 1
    @inbounds for (g_idx, test_nrl) in enumerate(nrl_grid)
        sc = 0.0
        omega = 2.0 * π / test_nrl
        for i in min_lag_idx:max_lag_idx
            sc += det_ac[i] * cos(omega * lags[i])
        end
        scores[g_idx] = sc / n_active
    end

    best_nrl, exp_nrl, _, best_score = spectral_nrl_moments(scores, nrl_grid; lobe_half_width = 15.0)
    return (nrl = isfinite(exp_nrl) ? exp_nrl : best_nrl, score = best_score)
end

"""
    _quadrature_projection(det_sig, coords, ref_pos, nrl_bp, weights)

Projects a detrended spatial signal `det_sig` onto cosine and sine carriers at period `nrl_bp`
anchored at `ref_pos`:
    det_sig(x) ≈ A * cos(2π * (x - ref_pos) / nrl_bp - ϕ)
where `ϕ = atan(S, C) ∈ (-π, π]` is the linker phase angle at `ref_pos` (`0` = linker peak at `ref_pos`,
`±π` = nucleosome dyad trough at `ref_pos`).
"""
function _quadrature_projection(
    det_sig::AbstractVector{Float64},
    coords::AbstractVector{Float64},
    ref_pos::Float64,
    nrl_bp::Float64,
    weights::AbstractVector{Float64}
)
    n = length(det_sig)
    if n == 0 || !isfinite(nrl_bp) || nrl_bp <= 0.0
        return (c_coef = NaN, s_coef = NaN, amp = NaN, phase_rad = NaN, r2 = NaN)
    end

    omega = 2.0 * π / nrl_bp
    sum_wc  = 0.0
    sum_ws  = 0.0
    sum_wc2 = 0.0
    sum_ws2 = 0.0
    sum_wy2 = 0.0

    @inbounds for i in 1:n
        w = weights[i]
        w <= 0.0 && continue
        y = det_sig[i]
        isfinite(y) || continue
        theta = omega * (coords[i] - ref_pos)
        c = cos(theta)
        s = sin(theta)
        sum_wc  += w * y * c
        sum_ws  += w * y * s
        sum_wc2 += w * c * c
        sum_ws2 += w * s * s
        sum_wy2 += w * y * y
    end

    if sum_wc2 <= 1e-12 || sum_ws2 <= 1e-12
        return (c_coef = NaN, s_coef = NaN, amp = NaN, phase_rad = NaN, r2 = NaN)
    end

    c_coef = sum_wc / sum_wc2
    s_coef = sum_ws / sum_ws2
    amp    = hypot(c_coef, s_coef)
    phi    = atan(s_coef, c_coef)

    # Compute weighted R^2 of the harmonic fit
    ssr = 0.0
    @inbounds for i in 1:n
        w = weights[i]
        w <= 0.0 && continue
        y = det_sig[i]
        isfinite(y) || continue
        theta = omega * (coords[i] - ref_pos)
        yhat = c_coef * cos(theta) + s_coef * sin(theta)
        res = y - yhat
        ssr += w * res * res
    end
    r2 = sum_wy2 > 1e-12 ? clamp(1.0 - ssr / sum_wy2, 0.0, 1.0) : 0.0

    return (c_coef = c_coef, s_coef = s_coef, amp = amp, phase_rad = phi, r2 = r2)
end

@inline _wrap_phase_rad(phi::Float64) = atan(sin(phi), cos(phi))
@inline _wrap_phase_deg(deg::Float64) = rad2deg(atan(sind(deg), cosd(deg)))

"""
    cluster_phase_shift(clustering_or_path;
                        feature::Symbol = :mod_6mA,
                        nrl_source::Symbol = :cluster_6mA,
                        fixed_nrl::Union{Nothing, Real} = nothing,
                        ref_pos::Union{Nothing, Real} = nothing,
                        local_window_bp::Real = 550.0,
                        detrend_bp::Real = 180.0,
                        smooth_bp::Real = 25.0,
                        flank_exclusion_bp::Real = 75.0,
                        weight_by_envelope::Bool = true)

Computes the nucleosome array phase shift (in radians, degrees, NRL cycles, and base pairs)
and spatial phasing localization (Left vs. Center vs. Right of the peak anchor `ref_pos`)
for all clusters in a clustered locus (`clustering` NamedTuple or `.jld2` file path).

### Phase Convention (anchored at `ref_pos`, default = midpoint of `clustering.peakloc`):
When genomic positions are normalized by the cluster's NRL `L` (`u = (x - ref_pos) / L`),
the detrended linker/6mA accessibility wave is modeled as:
    `s(x) ≈ A * cos(2π * (x - ref_pos - Δx_linker) / L) = A * cos(2π * (x - ref_pos) / L - ϕ)`
- `phase_deg = 0°` (`linker_offset_bp = 0`): a **linker peak** (6mA maximum) is centered at `ref_pos`.
- `phase_deg = ±180°` (`dyad_offset_bp = 0`): a **nucleosome dyad** (6mA trough) is centered at `ref_pos`.
- `phase_deg > 0°` (`linker_offset_bp > 0`): nearest linker peak is shifted **right** (`+bp`) of `ref_pos`.
- `phase_deg < 0°` (`linker_offset_bp < 0`): nearest linker peak is shifted **left** (`-bp`) of `ref_pos`.

### Spatial Localization on Short (~1.4 kb) Windows:
Uses short-window (`local_window_bp ≈ 550 bp`, ~3 nucleosomes) tricube quadrature demodulation
plus Left-half vs. Right-half centroid autocorrelation to determine whether phasing sits predominantly
to the `:left`, `:right`, `:center`, or `:both` sides of `ref_pos`, and weights the phase estimate
by the local phasing envelope so unphased flanks do not dilute the phase angle.
"""
function cluster_phase_shift(
    clustering_or_path;
    feature::Symbol = :mod_6mA,
    nrl_source::Symbol = :cluster_6mA,
    fixed_nrl::Union{Nothing, Real} = nothing,
    ref_pos::Union{Nothing, Real} = nothing,
    local_window_bp::Real = 550.0,
    detrend_bp::Real = 180.0,
    smooth_bp::Real = 25.0,
    flank_exclusion_bp::Real = 75.0,
    weight_by_envelope::Bool = true
)
    clustering = clustering_or_path isa AbstractString ? load_clustering(clustering_or_path) : clustering_or_path
    loc = clustering.loc
    peakloc = hasproperty(clustering, :peakloc) ? clustering.peakloc : loc
    x0 = isnothing(ref_pos) ? 0.5 * (first(peakloc) + last(peakloc)) : Float64(ref_pos)

    ct = clustering.clustertable
    k_total = clustering.optimal_clustering.optimal_k
    counts = clustering.optimal_clustering.optimal_model.counts

    # 1. Extract spatial profiles (n_pos × k_total) where peaks = linkers, troughs = nucleosome dyads
    coords, raw_profiles = if feature === :mod_6mA
         Float64.(collect(loc)), clustermean(clustering; pilefun = pilemod_6mA!)
    elseif feature === :msp || feature === :linker
        Float64.(collect(loc)), clustermean(clustering; pilefun = pilemsp!)
    elseif feature === :nuc
        # Invert nucleosome footprint profile so peaks = linkers and troughs = dyads (consistent phase convention)
        Float64.(collect(loc)), 1.0 .- clustermean(clustering; pilefun = pilenuc!)
    elseif feature === :fire
        Float64.(collect(loc)), clustermean(clustering; pilefun = pilefire!)
    elseif feature === :cm_6mA
        Float64.(collect(clustering.CM.ldx)), Matrix{Float64}(featureblock(clustering.CM, :mod_6mA; M = clustering.optimal_clustering.optimal_model.centers))
    elseif feature === :cm_fire
        Float64.(collect(clustering.CM.ldx)), Matrix{Float64}(featureblock(clustering.CM, :fire; M = clustering.optimal_clustering.optimal_model.centers))
    else
        throw(ArgumentError("Unsupported feature=$feature; choose :mod_6mA, :msp, :nuc, :fire, :cm_6mA, or :cm_fire"))
    end

    n_pos = length(coords)
    dx = n_pos > 1 ? max(1.0, abs(coords[2] - coords[1])) : 1.0

    # 2. Detrend each cluster profile spatially over ~1 nucleosome repeat (detrend_bp)
    detrended_profiles = zeros(Float64, n_pos, k_total)
    for c in 1:k_total
        _spatial_detrend!(
            view(detrended_profiles, :, c),
            view(raw_profiles, :, c),
            coords;
            detrend_bp = detrend_bp,
            smooth_bp = smooth_bp
        )
    end

    # 3. Determine NRL per cluster (and consensus closed-cluster NRL fallback)
    full_nrls   = fill(NaN, k_total)
    full_scores = fill(NaN, k_total)
    is_closed_vec = falses(k_total)

    for c in 1:k_total
        # High-resolution spectral NRL on the spatial profile
        sub_full = _subwindow_centroid_nrl(view(detrended_profiles, :, c), dx; max_lag_bp = min(750.0, 0.65 * (last(coords) - first(coords))))
        full_scores[c] = sub_full.score

        row_idx = findfirst(==(c), ct.cluster)
        ct_closed_fire = (!isnothing(row_idx) && hasproperty(ct, :is_closed)) ? Bool(coalesce(ct.is_closed[row_idx], false)) : false
        ct_closed_6mA  = (!isnothing(row_idx) && hasproperty(ct, :is_closed_6mA)) ? Bool(coalesce(ct.is_closed_6mA[row_idx], false)) : false
        is_closed_vec[c] = ct_closed_fire || ct_closed_6mA || (isfinite(sub_full.score) && sub_full.score >= 0.035)

        if !isnothing(fixed_nrl)
            full_nrls[c] = Float64(fixed_nrl)
        elseif nrl_source === :cluster_fire && !isnothing(row_idx) && hasproperty(ct, :nrl) && !ismissing(ct.nrl[row_idx])
            full_nrls[c] = Float64(ct.nrl[row_idx])
        elseif nrl_source === :cluster_6mA && !isnothing(row_idx) && hasproperty(ct, :nrl_6mA) && !ismissing(ct.nrl_6mA[row_idx])
            # Prefer continuous local-lobe expectation if within 12 bp of integer table value
            ct_val = Float64(ct.nrl_6mA[row_idx])
            full_nrls[c] = (isfinite(sub_full.nrl) && abs(sub_full.nrl - ct_val) <= 12.0) ? sub_full.nrl : ct_val
        elseif isfinite(sub_full.nrl)
            full_nrls[c] = sub_full.nrl
        elseif !isnothing(row_idx) && hasproperty(ct, :nrl) && !ismissing(ct.nrl[row_idx])
            full_nrls[c] = Float64(ct.nrl[row_idx])
        end
    end

    # Compute read-weighted consensus NRL across closed clusters
    sw_nrl = 0.0
    sw_cnt = 0.0
    for c in 1:k_total
        if is_closed_vec[c] && isfinite(full_nrls[c])
            w_c = Float64(counts[c])
            sw_nrl += w_c * full_nrls[c]
            sw_cnt += w_c
        end
    end
    consensus_nrl = sw_cnt > 0.0 ? (sw_nrl / sw_cnt) : 185.0

    for c in 1:k_total
        if nrl_source === :consensus || !isfinite(full_nrls[c])
            full_nrls[c] = consensus_nrl
        end
    end

    # 4. Short-window quadrature demodulation along the locus + Left/Center/Right sub-region analysis
    half_win_bp = 0.5 * Float64(local_window_bp)
    local_amp       = zeros(Float64, n_pos, k_total)
    local_phase_rad = fill(NaN, n_pos, k_total)
    local_r2        = zeros(Float64, n_pos, k_total)
    fitted_waves    = zeros(Float64, n_pos, k_total)

    win_weights = zeros(Float64, n_pos)
    left_weights   = Float64[(coords[i] < x0 - flank_exclusion_bp) ? 1.0 : 0.0 for i in 1:n_pos]
    center_weights = Float64[(abs(coords[i] - x0) <= 250.0) ? 1.0 : 0.0 for i in 1:n_pos]
    right_weights  = Float64[(coords[i] > x0 + flank_exclusion_bp) ? 1.0 : 0.0 for i in 1:n_pos]

    left_idx  = findall(x -> x <= x0 + 100.0, coords)
    right_idx = findall(x -> x >= x0 - 100.0, coords)

    phase_rad_vec       = fill(NaN, k_total)
    phase_deg_vec       = fill(NaN, k_total)
    phase_cycles_vec    = fill(NaN, k_total)
    linker_offset_vec   = fill(NaN, k_total)
    dyad_offset_vec     = fill(NaN, k_total)
    harmonic_amp_vec    = fill(NaN, k_total)
    harmonic_r2_vec     = fill(NaN, k_total)

    amp_left_vec        = fill(NaN, k_total)
    amp_center_vec      = fill(NaN, k_total)
    amp_right_vec       = fill(NaN, k_total)
    phase_deg_left_vec  = fill(NaN, k_total)
    phase_deg_center_vec = fill(NaN, k_total)
    phase_deg_right_vec = fill(NaN, k_total)
    lr_phase_jump_deg   = fill(NaN, k_total)

    nrl_left_vec        = fill(NaN, k_total)
    score_left_vec      = fill(NaN, k_total)
    nrl_right_vec       = fill(NaN, k_total)
    score_right_vec     = fill(NaN, k_total)

    centroid_offset_vec = fill(NaN, k_total)
    asymmetry_vec       = fill(NaN, k_total)
    phased_side_vec     = Vector{Symbol}(undef, k_total)

    for c in 1:k_total
        L = full_nrls[c]
        det_c = view(detrended_profiles, :, c)

        # 4a. Sliding-window complex demodulation at wavelength L
        for i in 1:n_pos
            xc = coords[i]
            @inbounds for j in 1:n_pos
                u = abs(coords[j] - xc) / half_win_bp
                win_weights[j] = u < 1.0 ? (1.0 - u^3)^3 : 0.0
            end
            q = _quadrature_projection(det_c, coords, x0, L, win_weights)
            local_amp[i, c]       = isfinite(q.amp) ? q.amp : 0.0
            local_phase_rad[i, c] = q.phase_rad
            local_r2[i, c]        = isfinite(q.r2) ? q.r2 : 0.0
        end

        # 4b. Left vs Right half-window spectral NRL on the cluster centroid
        if length(left_idx) >= 20
            res_l = _subwindow_centroid_nrl(view(det_c, left_idx), dx; max_lag_bp = min(480.0, 0.75 * length(left_idx) * dx))
            nrl_left_vec[c]   = res_l.nrl
            score_left_vec[c] = res_l.score
        end
        if length(right_idx) >= 20
            res_r = _subwindow_centroid_nrl(view(det_c, right_idx), dx; max_lag_bp = min(480.0, 0.75 * length(right_idx) * dx))
            nrl_right_vec[c]   = res_r.nrl
            score_right_vec[c] = res_r.score
        end

        # 4c. Sub-region (Left, Center, Right) quadrature phase and amplitude
        q_left   = _quadrature_projection(det_c, coords, x0, L, left_weights)
        q_center = _quadrature_projection(det_c, coords, x0, L, center_weights)
        q_right  = _quadrature_projection(det_c, coords, x0, L, right_weights)

        amp_left_vec[c]   = mean(local_amp[i, c] for i in 1:n_pos if left_weights[i] > 0.0)
        amp_center_vec[c] = mean(local_amp[i, c] for i in 1:n_pos if center_weights[i] > 0.0)
        amp_right_vec[c]  = mean(local_amp[i, c] for i in 1:n_pos if right_weights[i] > 0.0)

        phase_deg_left_vec[c]   = rad2deg(q_left.phase_rad)
        phase_deg_center_vec[c] = rad2deg(q_center.phase_rad)
        phase_deg_right_vec[c]  = rad2deg(q_right.phase_rad)
        if isfinite(q_left.phase_rad) && isfinite(q_right.phase_rad)
            lr_phase_jump_deg[c] = rad2deg(_wrap_phase_rad(q_right.phase_rad - q_left.phase_rad))
        end

        # 4d. Global cluster phase (weighted by local phasing envelope^2 so well-phased sub-regions dominate)
        @inbounds for i in 1:n_pos
            win_weights[i] = weight_by_envelope ? max(local_amp[i, c]^2, 1e-8) : 1.0
        end
        q_glob = _quadrature_projection(det_c, coords, x0, L, win_weights)

        phi = q_glob.phase_rad
        phase_rad_vec[c]    = phi
        phase_deg_vec[c]    = rad2deg(phi)
        phase_cycles_vec[c] = phi / (2.0 * π)
        linker_offset_vec[c] = (phi / (2.0 * π)) * L
        dyad_phi             = _wrap_phase_rad(phi - π)
        dyad_offset_vec[c]   = (dyad_phi / (2.0 * π)) * L
        harmonic_amp_vec[c]  = q_glob.amp
        harmonic_r2_vec[c]   = q_glob.r2

        # Reconstruct fitted wave across the locus
        omega = 2.0 * π / L
        @inbounds for i in 1:n_pos
            fitted_waves[i, c] = q_glob.amp * cos(omega * (coords[i] - x0) - phi)
        end

        # 4e. Spatial phasing center of mass & left/right asymmetry
        sum_a2 = 0.0
        sum_a2x = 0.0
        @inbounds for i in 1:n_pos
            a2 = local_amp[i, c]^2
            sum_a2 += a2
            sum_a2x += a2 * (coords[i] - x0)
        end
        centroid_offset_vec[c] = sum_a2 > 1e-12 ? (sum_a2x / sum_a2) : 0.0
        al = amp_left_vec[c]
        ar = amp_right_vec[c]
        ac = amp_center_vec[c]
        asym = (ar - al) / (ar + al + 1e-12)
        asymmetry_vec[c] = asym

        phased_side_vec[c] = if !is_closed_vec[c] && q_glob.amp < 0.015
            :unphased
        elseif asym <= -0.15
            :left
        elseif asym >= 0.15
            :right
        elseif ac > 1.15 * max(al, ar)
            :center
        else
            :both
        end
    end

    # 5. Pairwise phase differences between clusters (wrapped to (-180°, 180°] and (-L/2, L/2] bp)
    pairwise_diff_deg = fill(NaN, k_total, k_total)
    pairwise_diff_bp  = fill(NaN, k_total, k_total)
    for i in 1:k_total, j in 1:k_total
        if isfinite(phase_rad_vec[i]) && isfinite(phase_rad_vec[j])
            dphi = _wrap_phase_rad(phase_rad_vec[i] - phase_rad_vec[j])
            pairwise_diff_deg[i, j] = rad2deg(dphi)
            mean_L = 0.5 * (full_nrls[i] + full_nrls[j])
            pairwise_diff_bp[i, j]  = (dphi / (2.0 * π)) * mean_L
        end
    end

    summary_df = DataFrame(
        cluster             = collect(1:k_total),
        n_reads             = Int.(counts),
        is_closed           = Bool.(is_closed_vec),
        nrl_bp              = round.(full_nrls, digits = 1),
        phasing_score       = round.(full_scores, digits = 4),
        phase_deg           = round.(phase_deg_vec, digits = 1),
        phase_rad           = round.(phase_rad_vec, digits = 3),
        phase_cycles        = round.(phase_cycles_vec, digits = 3),
        linker_offset_bp    = round.(linker_offset_vec, digits = 1),
        dyad_offset_bp      = round.(dyad_offset_vec, digits = 1),
        harmonic_amp        = round.(harmonic_amp_vec, digits = 4),
        harmonic_r2         = round.(harmonic_r2_vec, digits = 3),
        phased_side         = phased_side_vec,
        phasing_asymmetry   = round.(asymmetry_vec, digits = 3),
        phasing_centroid_bp = round.(centroid_offset_vec, digits = 1),
        amp_left            = round.(amp_left_vec, digits = 4),
        amp_center          = round.(amp_center_vec, digits = 4),
        amp_right           = round.(amp_right_vec, digits = 4),
        phase_deg_left      = round.(phase_deg_left_vec, digits = 1),
        phase_deg_center    = round.(phase_deg_center_vec, digits = 1),
        phase_deg_right     = round.(phase_deg_right_vec, digits = 1),
        lr_phase_jump_deg   = round.(lr_phase_jump_deg, digits = 1),
        nrl_left_bp         = round.(nrl_left_vec, digits = 1),
        score_left          = round.(score_left_vec, digits = 4),
        nrl_right_bp        = round.(nrl_right_vec, digits = 1),
        score_right         = round.(score_right_vec, digits = 4)
    )

    return (;
        table               = summary_df,
        consensus_nrl       = consensus_nrl,
        ref_pos             = x0,
        feature             = feature,
        local_window_bp     = Float64(local_window_bp),
        coords              = coords,
        raw_profiles        = raw_profiles,
        detrended_profiles  = detrended_profiles,
        fitted_waves        = fitted_waves,
        local_amp           = local_amp,
        local_phase_rad     = local_phase_rad,
        local_r2            = local_r2,
        pairwise_diff_deg   = pairwise_diff_deg,
        pairwise_diff_bp    = pairwise_diff_bp,
        clustering          = clustering
    )
end

"""
    plot_cluster_phase_shift(phase_or_clustering;
                             clusters = nothing,
                             closed_only::Bool = true,
                             figure_size::Tuple{Int, Int} = (1450, 780),
                             kwargs...)

Visualizes the closed-cluster nucleosome phase shift and spatial phasing localization:
1. **Top-Left**: Detrended cluster profiles and fitted cosine waves plotted in **NRL-normalized coordinates**
   `u = (x - ref_pos) / NRL_k` (in nucleosome cycles relative to peak center `ref_pos`), showing the phase
   offset of linker peaks (`▲`) and nucleosome dyads (`▼`) across clusters.
2. **Bottom-Left**: Sliding-window spatial phasing envelope `A_k(x)` across genomic position `x - ref_pos` (bp),
   highlighting which clusters are phased on the Left vs. Center vs. Right of the peak.
3. **Top-Right**: Polar phase compass `(C_k, S_k) = A_k * (cos ϕ_k, sin ϕ_k)` comparing global, Left-flank,
   and Right-flank phase angles and amplitudes.
4. **Bottom-Right**: Direct comparison of linker phase offset (in bp and degrees) and Left vs. Right phasing amplitude per cluster.
"""
function plot_cluster_phase_shift(
    phase_or_clustering;
    clusters::Union{Nothing, AbstractVector{<:Integer}} = nothing,
    closed_only::Bool = true,
    figure_size::Tuple{Int, Int} = (1450, 780),
    kwargs...
)
    res = (phase_or_clustering isa NamedTuple && hasproperty(phase_or_clustering, :pairwise_diff_deg)) ?
          phase_or_clustering :
          cluster_phase_shift(phase_or_clustering; kwargs...)

    df = res.table
    sel_clusters = if !isnothing(clusters)
        Int.(clusters)
    elseif closed_only && any(df.is_closed)
        df.cluster[df.is_closed]
    else
        collect(1:nrow(df))
    end

    f = Figure(size = figure_size)
    palette = [:navy, :darkorange, :teal, :crimson, :purple, :forestgreen, :goldenrod, :dodgerblue, :firebrick]

    # Panel 1 (Top-Left): NRL-normalized phase waves u = (x - ref_pos) / NRL_k
    ax_wave = Axis(
        f[1, 1],
        title = "NRL-Normalized Phase Waves (scaled to each cluster's NRL)",
        xlabel = "Normalized Position (x - x₀) / NRL (nucleosome cycles from peak center)",
        ylabel = "Cluster (offset detrended 6mA wave)",
        xticks = -4:1:4,
        xgridvisible = true,
        ygridvisible = false
    )
    vlines!(ax_wave, [-3, -2, -1, 0, 1, 2, 3], color = (:grey60, 0.35), linestyle = :dot, linewidth = 1)
    vlines!(ax_wave, [0.0], color = :black, linestyle = :dash, linewidth = 1.5)

    # Panel 2 (Bottom-Left): Spatial Phasing Envelope A_k(x) (Left vs Center vs Right)
    ax_env = Axis(
        f[2, 1],
        title = "Spatial Phasing Envelope A(x) (window = $(round(Int, res.local_window_bp)) bp)",
        xlabel = "Genomic Offset from Peak Center x - x₀ (bp)",
        ylabel = "Local Phasing Amplitude A(x)",
        xgridvisible = false,
        ygridvisible = false
    )
    if hasproperty(res.clustering, :peakloc)
        pl = res.clustering.peakloc
        vspan!(ax_env, first(pl) - res.ref_pos, last(pl) - res.ref_pos, color = (:royalblue, 0.14))
    end
    vlines!(ax_env, [0.0], color = :black, linestyle = :dash, linewidth = 1.5)

    # Compute vertical spacing for stacked normalized waves in Panel 1
    max_amp = isempty(sel_clusters) ? 0.05 : maximum(max(0.02, maximum(abs, view(res.detrended_profiles, :, c))) for c in sel_clusters)
    row_step = 2.4 * max_amp
    ytick_pos = Float64[]
    ytick_lbl = String[]

    x_rel = res.coords .- res.ref_pos

    for (idx, c) in enumerate(sel_clusters)
        col = palette[mod1(idx, length(palette))]
        row_y = -Float64(idx - 1) * row_step
        push!(ytick_pos, row_y)
        L = df.nrl_bp[c]
        phi_deg = df.phase_deg[c]
        dl_bp   = df.linker_offset_bp[c]
        side    = df.phased_side[c]
        push!(ytick_lbl, "C$c (NRL=$(round(Int, L))bp,\nΔx=$(dl_bp >= 0 ? "+" : "")$(dl_bp)bp, $(side))")

        u_coords = x_rel ./ L
        det_y    = view(res.detrended_profiles, :, c)
        fit_y    = view(res.fitted_waves, :, c)
        env_y    = view(res.local_amp, :, c)

        # Baseline & raw detrended wave
        hlines!(ax_wave, [row_y], color = (:grey70, 0.5), linewidth = 0.8)
        lines!(ax_wave, u_coords, row_y .+ det_y, color = (col, 0.45), linewidth = 1.3)
        # Envelope-modulated harmonic wave
        mod_wave = env_y .* cos.(2.0 * π .* u_coords .- df.phase_rad[c])
        lines!(ax_wave, u_coords, row_y .+ mod_wave, color = col, linewidth = 2.4, label = "Cluster $c (ϕ=$(phi_deg)°)")
        lines!(ax_wave, u_coords, row_y .+ fit_y, color = (col, 0.65), linestyle = :dash, linewidth = 1.2)

        # Mark nearest linker peak (circle) and dyad trough (diamond) near u = 0
        u_linker = df.phase_cycles[c]
        u_dyad   = _wrap_phase_rad(df.phase_rad[c] - π) / (2.0 * π)
        scatter!(ax_wave, [u_linker], [row_y + df.harmonic_amp[c]], color = col, marker = :utriangle, markersize = 11, strokecolor = :black, strokewidth = 1)
        scatter!(ax_wave, [u_dyad],   [row_y - df.harmonic_amp[c]], color = :white, marker = :dtriangle, markersize = 11, strokecolor = col, strokewidth = 1.5)

        # Panel 2: Local phasing amplitude trajectory
        lines!(ax_env, x_rel, env_y, color = col, linewidth = 2.4, label = "C$c ($(side), asym=$(df.phasing_asymmetry[c]))")
        vlines!(ax_env, [df.phasing_centroid_bp[c]], color = (col, 0.7), linestyle = :dot, linewidth = 1.5)
    end

    ax_wave.yticks = (ytick_pos, ytick_lbl)
    xlims!(ax_wave, -3.5, 3.5)
    xlims!(ax_env, first(x_rel), last(x_rel))
    !isempty(sel_clusters) && axislegend(ax_env, position = :rt, framevisible = false, labelsize = 10)

    # Panel 3 (Top-Right): Phase Circle / Quadrature Compass (C_k, S_k)
    ax_polar = Axis(
        f[1, 2],
        title = "Phase Compass at Peak Center (0° = Linker at x₀, ±180° = Dyad at x₀)",
        xlabel = "In-Phase Cosine Projection C = A cos(ϕ)  [+Linker / -Dyad at x₀]",
        ylabel = "Quadrature Sine Projection S = A sin(ϕ)  [+Shifted Right / -Shifted Left]",
        aspect = DataAspect(),
        xgridvisible = false,
        ygridvisible = false
    )
    rmax = isempty(sel_clusters) ? 0.05 : 1.22 * maximum(max(df.harmonic_amp[c], df.amp_left[c], df.amp_right[c], 0.02) for c in sel_clusters)
    theta_grid = range(0, 2π, length = 180)
    for r_ring in (0.5 * rmax, 0.85 * rmax)
        lines!(ax_polar, r_ring .* cos.(theta_grid), r_ring .* sin.(theta_grid), color = (:grey70, 0.5), linestyle = :dot)
    end
    hlines!(ax_polar, [0.0], color = :grey60, linewidth = 1)
    vlines!(ax_polar, [0.0], color = :grey60, linewidth = 1)

    for (idx, c) in enumerate(sel_clusters)
        col = palette[mod1(idx, length(palette))]
        amp = df.harmonic_amp[c]
        phi = df.phase_rad[c]
        cx  = amp * cos(phi)
        sy  = amp * sin(phi)

        lines!(ax_polar, [0.0, cx], [0.0, sy], color = col, linewidth = 2.8)
        scatter!(ax_polar, [cx], [sy], color = col, markersize = 13, strokecolor = :black, strokewidth = 1.2,
                 label = "C$c: ϕ=$(df.phase_deg[c])° ($(df.linker_offset_bp[c]) bp)")

        # Also plot Left-flank ('L') and Right-flank ('R') phase vectors faintly
        if isfinite(df.phase_deg_left[c]) && isfinite(df.amp_left[c])
            xl = df.amp_left[c] * cosd(df.phase_deg_left[c])
            yl = df.amp_left[c] * sind(df.phase_deg_left[c])
            scatter!(ax_polar, [xl], [yl], color = (col, 0.55), marker = :rect, markersize = 8)
        end
        if isfinite(df.phase_deg_right[c]) && isfinite(df.amp_right[c])
            xr = df.amp_right[c] * cosd(df.phase_deg_right[c])
            yr = df.amp_right[c] * sind(df.phase_deg_right[c])
            scatter!(ax_polar, [xr], [yr], color = (col, 0.55), marker = :diamond, markersize = 9)
        end
    end
    xlims!(ax_polar, -rmax, rmax)
    ylims!(ax_polar, -rmax, rmax)
    !isempty(sel_clusters) && axislegend(ax_polar, position = :rb, framevisible = false, labelsize = 10)

    # Panel 4 (Bottom-Right): Left vs Right Phasing Amplitude & Phase Offset Summary
    ax_bar = Axis(
        f[2, 2],
        title = "Left vs. Center vs. Right Phasing Strength & Phase Offset",
        xlabel = "Cluster",
        ylabel = "Mean Phasing Envelope Amplitude",
        xticks = (1:length(sel_clusters), ["C$c\n(Δx=$(df.linker_offset_bp[c])bp)" for c in sel_clusters]),
        xgridvisible = false,
        ygridvisible = false
    )
    if !isempty(sel_clusters)
        xs = collect(1:length(sel_clusters))
        w_bar = 0.25
        barplot!(ax_bar, xs .- w_bar, [df.amp_left[c] for c in sel_clusters],   width = w_bar, color = :steelblue,  label = "Left Flank (x < x₀)")
        barplot!(ax_bar, xs,          [df.amp_center[c] for c in sel_clusters], width = w_bar, color = :slategray,  label = "Center (|x - x₀| ≤ 250bp)")
        barplot!(ax_bar, xs .+ w_bar, [df.amp_right[c] for c in sel_clusters],  width = w_bar, color = :darkorange, label = "Right Flank (x > x₀)")
        axislegend(ax_bar, position = :rt, framevisible = false, labelsize = 10)
    end

    colsize!(f.layout, 1, Relative(0.58))
    colsize!(f.layout, 2, Relative(0.42))
    return f
end
