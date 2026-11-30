#=
    stats/nrltrack.jl: Genome-wide streaming single-molecule Local NRL track generator.

    Streams coordinate-sorted / indexed BAM or CRAM files read-by-read without allocating
    per-read objects, evaluates local sliding-window NRL & phasing score on a chromosome
    `step_bp` grid, accumulates Welford online mean & variance per bin into a reusable
    chromosome-sized `VectorBuffer{NRLBinStat}`, writes sorted UCSC bedGraph tracks, and
    converts to BigWig via `bedGraphToBigWig` when available.
=#

using Printf

const ALL_NRL_TRACKS = (:mean_nrl, :std_nrl, :mean_score, :std_score, :n_phased, :n_cov)
const DEFAULT_NRL_TRACKS = (:mean_nrl, :std_nrl, :mean_score, :std_score)

"""
    NRLBinStat

Contiguous 40-byte `isbits` Welford accumulator for a single genomic grid bin `[(b-1)*step_bp, b*step_bp)`:
- `n_cov` / `mean_score` / `m2_score`: Accumulated across **all** covered QC-passing read windows
  (including windows with zero periodic signal, recorded as `score = 0.0`), providing an unbiased
  population phasing-strength track across open and closed chromatin.
- `n_phased` / `mean_nrl` / `m2_nrl`: Accumulated across windows with a finite NRL estimate passing
  `phasing_score >= min_phasing_score` and `std_nrl <= max_std_nrl`.
"""
struct NRLBinStat
    n_cov::Int32
    n_phased::Int32
    mean_nrl::Float64
    m2_nrl::Float64
    mean_score::Float64
    m2_score::Float64
end

@inline NRLBinStat() = NRLBinStat(Int32(0), Int32(0), 0.0, 0.0, 0.0, 0.0)

@inline function _welford_cov(s::NRLBinStat, score::Float64)::NRLBinStat
    n1 = s.n_cov + Int32(1)
    delta = score - s.mean_score
    mean1 = s.mean_score + delta / n1
    m2_1  = s.m2_score + delta * (score - mean1)
    return NRLBinStat(n1, s.n_phased, s.mean_nrl, s.m2_nrl, mean1, m2_1)
end

@inline function _welford_phased(s::NRLBinStat, nrl::Float64)::NRLBinStat
    n1 = s.n_phased + Int32(1)
    delta = nrl - s.mean_nrl
    mean1 = s.mean_nrl + delta / n1
    m2_1  = s.m2_nrl + delta * (nrl - mean1)
    return NRLBinStat(s.n_cov, n1, mean1, m2_1, s.mean_score, s.m2_score)
end

@inline _sample_std(m2::Float64, n::Int32)::Float64 =
    n >= Int32(2) ? sqrt(max(0.0, m2 / (n - Int32(1)))) : 0.0

"""
    NRLStreamWorkspace

Preallocated per-thread workspace for zero-allocation streaming Local NRL evaluation on `BamRecord`s.
"""
struct NRLStreamWorkspace
    nrl_ws::LocalNRLWorkspace
    sym_weights::Vector{Float64}
    sym_sqrt_weights::Vector{Float64}
    half_win_bins::Int
    expected_nrl::VectorBuffer{Float64}
    std_nrl::VectorBuffer{Float64}
    phasing_score::VectorBuffer{Float64}
    valid_cov::VectorBuffer{Bool}
    scratch::VectorBuffer{Float64}
end

function NRLStreamWorkspace(;
    dx::Int = 4,
    window_bp::Int = 2000,
    min_lag_bp::Int = 70,
    max_lag_bp::Int = 900,
    lag_decay_bp::Real = 500.0,
    min_nrl::Real = 140.0,
    max_nrl::Real = 240.0,
    nrl_step::Real = 1.0,
    detrend_bp::Real = 160.0,
    kernel::Symbol = :tricube,
    init_bp_capacity::Int = 100_000,
    init_win_capacity::Int = 2048
)
    nrl_ws = LocalNRLWorkspace(;
        dx = dx,
        min_lag_bp = min_lag_bp,
        max_lag_bp = max_lag_bp,
        lag_decay_bp = lag_decay_bp,
        min_nrl = min_nrl,
        max_nrl = max_nrl,
        nrl_step = nrl_step,
        detrend_bp = detrend_bp,
        init_bp_capacity = init_bp_capacity
    )
    half_win_bins = max(2, cld(window_bp ÷ 2, dx))
    full_w_bins   = 2 * half_win_bins
    _fill_window_weights!(nrl_ws.weights, full_w_bins, kernel)
    sym_weights      = copy(view(nrl_ws.weights.data, 1:full_w_bins))
    sym_sqrt_weights = sqrt.(sym_weights)

    return NRLStreamWorkspace(
        nrl_ws,
        sym_weights,
        sym_sqrt_weights,
        half_win_bins,
        VectorBuffer{Float64}(init_win_capacity),
        VectorBuffer{Float64}(init_win_capacity),
        VectorBuffer{Float64}(init_win_capacity),
        VectorBuffer{Bool}(init_win_capacity),
        VectorBuffer{Float64}(init_win_capacity)
    )
end

"""
    _smooth_mode_trajectory_inplace!(mode_nrl, std_nrl, phasing_score, scratch; despike=true, max_jump_bp=15.0, smooth_bw=1.2)

Non-allocating version of `smooth_mode_trajectory!` using `scratch::VectorBuffer{Float64}`.
"""
function _smooth_mode_trajectory_inplace!(
    mode_nrl::AbstractVector{Float64},
    std_nrl::AbstractVector{Float64},
    phasing_score::AbstractVector{Float64},
    scratch::VectorBuffer{Float64};
    despike::Bool = true,
    max_jump_bp::Float64 = 15.0,
    smooth_bw::Float64 = 1.2
)
    n = length(mode_nrl)
    n <= 1 && return mode_nrl

    if despike && n >= 3
        setlength!(scratch, n)
        orig = view(scratch.data, 1:n)
        copyto!(orig, mode_nrl)
        @inbounds for i in 2:(n - 1)
            a, b, c = orig[i - 1], orig[i], orig[i + 1]
            if isfinite(a) && isfinite(b) && isfinite(c)
                m = _median3(a, b, c)
                if abs(b - m) > max_jump_bp
                    mode_nrl[i] = m
                end
            end
        end
        if isfinite(mode_nrl[1]) && isfinite(mode_nrl[2]) && isfinite(mode_nrl[3])
            if abs(mode_nrl[1] - mode_nrl[2]) > max_jump_bp && abs(mode_nrl[2] - mode_nrl[3]) <= max_jump_bp
                mode_nrl[1] = mode_nrl[2]
            end
        end
        if isfinite(mode_nrl[n]) && isfinite(mode_nrl[n - 1]) && isfinite(mode_nrl[n - 2])
            if abs(mode_nrl[n] - mode_nrl[n - 1]) > max_jump_bp && abs(mode_nrl[n - 1] - mode_nrl[n - 2]) <= max_jump_bp
                mode_nrl[n] = mode_nrl[n - 1]
            end
        end
    end

    if smooth_bw > 0.05
        setlength!(scratch, n)
        src = view(scratch.data, 1:n)
        copyto!(src, mode_nrl)
        half_span = max(1, ceil(Int, 3.0 * smooth_bw))
        inv_2bw2 = 0.5 / (smooth_bw * smooth_bw)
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
    extract_record_signal!(raw_buf, bin_buf, record, recorddata, span; kwargs...) -> Tuple{Bool, Int}

Extracts a 1D signal directly from a streaming `BamRecord` + `StencillingData` over `span`
into `raw_buf` and spatially bins into `bin_buf` at resolution `dx` without heap allocations.
Also enforces read-level 6mA QC (`frac_6mA_mod <= mod_6mA_thresh` and `total_6mA_sites >= min_6mA_sites`).
Returns `(passed_qc, n_bins)`.
"""
function extract_record_signal!(
    raw_buf::VectorBuffer{Float64},
    bin_buf::VectorBuffer{Float64},
    record::BamRecord,
    recorddata,
    span::UnitRange{Int};
    feature::Symbol = :mod_6mA,
    dx::Int = 4,
    prob_thresh::Int = 230,
    mod_6mA_thresh::Float64 = 0.10,
    min_6mA_sites::Int = 10,
    weight_fire::Float64 = 1.0,
    weight_linker::Float64 = 1.0,
    weight_nuc::Float64 = 0.0,
    weight_mod::Float64 = 1.0
)::Tuple{Bool, Int}
    n_bp = length(span)
    start_coord = first(span)
    setlength!(raw_buf, n_bp)
    fill!(raw_buf, 0.0)

    if feature === :mod_6mA || feature === :mod_5mC || mod_6mA_thresh < 1.0
        total_6mA_mod = 0
        total_6mA_unmod = 0
        is_pos = ispositive(record)

        for mi in ModIterator(record, recorddata)
            if mi.mod == mod_6mA
                if mi.prob > prob_thresh
                    total_6mA_mod += 1
                    if feature === :mod_6mA
                        gp = genomecoords(mi.pos, record, recorddata, onebased = true)
                        idx = gp - start_coord + 1
                        if 1 <= idx <= n_bp
                            @inbounds raw_buf[idx] += weight_mod
                        end
                    end
                else
                    total_6mA_unmod += 1
                end
            elseif feature === :mod_5mC && mi.mod == mod_5mC && mi.prob > prob_thresh
                gp = genomecoords(mi.pos, record, recorddata, onebased = true)
                if gp > 1
                    gp_adj = is_pos ? gp : (gp - 1)
                    idx = gp_adj - start_coord + 1
                    if 1 <= idx <= n_bp
                        @inbounds raw_buf[idx] += weight_mod
                    end
                end
            end
        end

        total_sites = total_6mA_mod + total_6mA_unmod
        if feature === :mod_6mA && total_sites < min_6mA_sites
            return (false, 0)
        end
        if total_sites > 0 && (total_6mA_mod / total_sites) > mod_6mA_thresh
            return (false, 0)
        end
    end

    if feature === :fire || feature === :fire_elem || feature === :linker
        for (s, l, q) in firemsps(record, recorddata)
            is_fire_elem = q > 0.9 * 255
            if feature === :fire || (feature === :fire_elem && is_fire_elem) || (feature === :linker && !is_fire_elem)
                w_val = is_fire_elem ? weight_fire : weight_linker
                if w_val != 0.0
                    genstart, genstop = genomecoords(s, l, record, recorddata)
                    if !iszero(genstart) && !iszero(genstop)
                        i_start = max(1, genstart - start_coord + 1)
                        i_stop  = min(n_bp, genstop - start_coord + 1)
                        @inbounds for idx in i_start:i_stop
                            raw_buf[idx] += w_val
                        end
                    end
                end
            end
        end
    end

    if (feature === :fire || feature === :nuc) && weight_nuc != 0.0
        for (s, l) in firenucs(record, recorddata)
            genstart, genstop = genomecoords(s, l, record, recorddata)
            if !iszero(genstart) && !iszero(genstop)
                i_start = max(1, genstart - start_coord + 1)
                i_stop  = min(n_bp, genstop - start_coord + 1)
                @inbounds for idx in i_start:i_stop
                    raw_buf[idx] += weight_nuc
                end
            end
        end
    end

    n_bins = cld(n_bp, dx)
    setlength!(bin_buf, n_bins)
    if dx == 1
        @inbounds for i in 1:n_bp
            bin_buf[i] = raw_buf[i]
        end
        return (true, n_bins)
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

    return (true, n_bins)
end

@inline function _ensure_chrom_bins!(chrom_buf::VectorBuffer{NRLBinStat}, needed_bins::Int)
    cur_len = length(chrom_buf)
    if needed_bins > cur_len
        setlength!(chrom_buf, needed_bins)
        @inbounds for i in (cur_len + 1):needed_bins
            chrom_buf[i] = NRLBinStat()
        end
    end
    return nothing
end

"""
    accumulate_record_nrl!(chrom_buf, sws, record, recorddata; kwargs...) -> Bool

Streams a single `BamRecord` through the local NRL matched-filter pipeline on the global
chromosome `step_bp` grid and updates `chrom_buf` in-place via Welford updates.
"""
function accumulate_record_nrl!(
    chrom_buf::VectorBuffer{NRLBinStat},
    sws::NRLStreamWorkspace,
    record::BamRecord,
    recorddata;
    max_chrom_bins::Int = typemax(Int),
    feature::Symbol = :mod_6mA,
    window_bp::Int = 2000,
    step_bp::Int = 100,
    edge_pad_bp::Int = 500,
    prob_thresh::Int = 230,
    mod_6mA_thresh::Float64 = 0.10,
    weight_fire::Float64 = 1.0,
    weight_linker::Float64 = 1.0,
    weight_nuc::Float64 = 0.0,
    weight_mod::Float64 = 1.0,
    power::Float64 = 2.0,
    lobe_half_width::Float64 = 15.0,
    despike::Bool = true,
    smooth_bw::Float64 = 1.2,
    min_active_bins::Int = 6,
    min_phasing_score::Float64 = 0.0,
    max_std_nrl::Float64 = 18.0,
    min_valid_windows::Int = 3
)::Bool
    ws = sws.nrl_ws
    dx = ws.dx
    lp = SMGReader.leftposition(record) + 1
    rp = SMGReader.rightposition(recorddata)

    half_win_bp  = window_bp ÷ 2
    half_step_bp = step_bp ÷ 2
    min_ov_bp    = max(600, window_bp - max(edge_pad_bp, 0))

    (rp - lp + 1 < min_ov_bp) && return false

    # Global grid bin `b` has 1-based center `c_pos = (b - 1) * step_bp + half_step_bp + 1`
    inner_left  = lp + edge_pad_bp
    inner_right = rp - edge_pad_bp
    inner_right < inner_left && return false

    b_first = max(1, cld(inner_left - half_step_bp, step_bp))
    b_last  = min(max_chrom_bins, fld(inner_right - half_step_bp - 1, step_bp) + 1)
    b_last < b_first && return false

    n_windows = b_last - b_first + 1

    c_first = (b_first - 1) * step_bp + half_step_bp + 1
    c_last  = (b_last - 1) * step_bp + half_step_bp + 1
    ext_start = max(lp, c_first - half_win_bp)
    ext_stop  = min(rp, c_last + half_win_bp - 1)
    (ext_stop - ext_start + 1 < min_ov_bp) && return false

    passed_qc, n_bins = extract_record_signal!(
        ws.raw_1bp, ws.binned, record, recorddata, ext_start:ext_stop;
        feature = feature,
        dx = dx,
        prob_thresh = prob_thresh,
        mod_6mA_thresh = mod_6mA_thresh,
        weight_fire = weight_fire,
        weight_linker = weight_linker,
        weight_nuc = weight_nuc,
        weight_mod = weight_mod
    )
    passed_qc || return false

    binned_data = view(ws.binned.data, 1:n_bins)

    setlength!(sws.expected_nrl, n_windows)
    setlength!(sws.std_nrl, n_windows)
    setlength!(sws.phasing_score, n_windows)
    setlength!(sws.valid_cov, n_windows)

    exp_vec = view(sws.expected_nrl.data, 1:n_windows)
    std_vec = view(sws.std_nrl.data, 1:n_windows)
    sc_vec  = view(sws.phasing_score.data, 1:n_windows)
    cov_vec = view(sws.valid_cov.data, 1:n_windows)

    fill!(exp_vec, NaN)
    fill!(std_vec, NaN)
    fill!(sc_vec, 0.0)
    fill!(cov_vec, false)

    half_w_bins = sws.half_win_bins
    full_w_bins = length(sws.sym_weights)

    @inbounds for w_idx in 1:n_windows
        b = b_first + w_idx - 1
        c_pos = (b - 1) * step_bp + half_step_bp + 1
        win_start_bp = c_pos - half_win_bp
        win_stop_bp  = win_start_bp + window_bp - 1

        ov_start = max(lp, win_start_bp)
        ov_stop  = min(rp, win_stop_bp)
        (ov_stop - ov_start + 1 < min_ov_bp) && continue

        b1 = cld(max(1, ov_start - ext_start + 1), dx)
        b2 = min(n_bins, cld(ov_stop - ext_start + 1, dx))
        actual_w_bins = b2 - b1 + 1
        local_max_lag = min(ws.max_lag_bins, actual_w_bins - 4)
        (local_max_lag <= ws.min_lag_bin + 10) && continue

        # Read genuinely covers this genomic window
        cov_vec[w_idx] = true

        # Slice symmetric c_pos-centered kernel weights so edge windows keep their kernel peak at c_pos
        c_bin = cld(max(1, c_pos - ext_start + 1), dx)
        left_bins = c_bin - b1
        w_start = clamp(half_w_bins - left_bins + 1, 1, max(1, full_w_bins - actual_w_bins + 1))
        w_stop  = w_start + actual_w_bins - 1
        w_view  = view(sws.sym_weights, w_start:w_stop)
        sw_view = view(sws.sym_sqrt_weights, w_start:w_stop)

        sig_view = view(binned_data, b1:b2)
        valid_ac = _local_weighted_autocor!(
            ws.ac_signal, ws.win_buf, sig_view, w_view, local_max_lag;
            min_active_bins = min_active_bins,
            sqrt_weights = sw_view
        )
        if !valid_ac
            # Keep sc_vec[w_idx] = 0.0 so unphased/flat windows contribute 0 to mean_score
            continue
        end

        _detrend_ac!(ws.detrended, ws.ac_signal, ws.detrend_half_w, ws.min_lag_bin, local_max_lag)
        mul!(ws.spec_buf, ws.cos_table, ws.detrended)

        moments = spectral_nrl_moments(ws.spec_buf, ws.periods; power = power, lobe_half_width = lobe_half_width)
        exp_vec[w_idx] = moments.expected_nrl
        std_vec[w_idx] = moments.std_nrl
        sc_vec[w_idx]  = (isfinite(moments.phasing_score) && moments.phasing_score > 0.0) ? moments.phasing_score : 0.0
    end

    _smooth_mode_trajectory_inplace!(
        exp_vec, std_vec, sc_vec, sws.scratch;
        despike = despike,
        max_jump_bp = lobe_half_width,
        smooth_bw = smooth_bw
    )

    # Count valid phased windows on this read before committing NRL values
    n_phased_read = 0
    @inbounds for w_idx in 1:n_windows
        cov_vec[w_idx] || continue
        nrl = exp_vec[w_idx]
        sc  = sc_vec[w_idx]
        sd  = std_vec[w_idx]
        if isfinite(nrl) && sc >= min_phasing_score && isfinite(sd) && sd <= max_std_nrl
            n_phased_read += 1
        end
    end
    commit_nrl = n_phased_read >= min_valid_windows

    _ensure_chrom_bins!(chrom_buf, b_last)

    @inbounds for w_idx in 1:n_windows
        cov_vec[w_idx] || continue
        b = b_first + w_idx - 1
        st = _welford_cov(chrom_buf[b], sc_vec[w_idx])
        if commit_nrl
            nrl = exp_vec[w_idx]
            sd  = std_vec[w_idx]
            if isfinite(nrl) && sc_vec[w_idx] >= min_phasing_score && isfinite(sd) && sd <= max_std_nrl
                st = _welford_phased(st, nrl)
            end
        end
        chrom_buf[b] = st
    end

    return true
end

"""
    load_chrom_sizes(path::AbstractString) -> Dict{String, Int}

Loads a standard 2-column UCSC `chrom.sizes` (or `.fai`) tab-separated file into `Dict{String, Int}`.
"""
function load_chrom_sizes(path::AbstractString)::Dict{String, Int}
    !isfile(path) && error("chrom_sizes file not found: $path")
    sizes = Dict{String, Int}()
    for line in eachline(path)
        s = strip(line)
        (isempty(s) || startswith(s, '#')) && continue
        parts = split(s, '\t')
        length(parts) < 2 && (parts = split(s))
        length(parts) >= 2 || continue
        len = tryparse(Int, parts[2])
        !isnothing(len) && len > 0 && (sizes[String(parts[1])] = len)
    end
    return sizes
end

function _infer_bam_chrom_sizes(bamfile::AbstractString)::Dict{String, Int}
    sizes = Dict{String, Int}()
    samtools = Sys.which("samtools")
    if !isnothing(samtools)
        try
            hdr_txt = read(`$samtools view -H $bamfile`, String)
            for line in split(hdr_txt, '\n')
                startswith(line, "@SQ\t") || continue
                sn = ""
                ln = 0
                for field in split(line, '\t')
                    if startswith(field, "SN:")
                        sn = String(SubString(field, 4))
                    elseif startswith(field, "LN:")
                        v = tryparse(Int, SubString(field, 4))
                        !isnothing(v) && (ln = v)
                    end
                end
                if !isempty(sn) && ln > 0
                    sizes[sn] = ln
                end
            end
        catch
            # Fallback handled by caller if samtools header read fails
        end
    end
    return sizes
end

@inline function _is_alt_or_decoy_chrom(c::AbstractString)::Bool
    return occursin('_', c) ||
           startswith(c, "chrUn") ||
           startswith(c, "HLA-") ||
           startswith(c, "GL0") ||
           startswith(c, "KI2") ||
           c == "chrM" || c == "MT" || c == "chrEBV"
end

const _TRACK_SUFFIX = Dict{Symbol, String}(
    :mean_nrl   => "mean_nrl",
    :std_nrl    => "std_nrl",
    :mean_score => "mean_phasing_score",
    :std_score  => "std_phasing_score",
    :n_phased   => "n_phased",
    :n_cov      => "n_cov"
)

@inline function _extract_bin_track_val(st::NRLBinStat, track::Symbol, min_reads::Int32, min_reads_std::Int32)::Float64
    if track === :mean_nrl
        return st.n_phased >= min_reads ? round(st.mean_nrl, digits = 2) : NaN
    elseif track === :std_nrl
        return st.n_phased >= min_reads_std ? round(_sample_std(st.m2_nrl, st.n_phased), digits = 2) : NaN
    elseif track === :mean_score
        return st.n_cov >= min_reads ? round(st.mean_score, digits = 5) : NaN
    elseif track === :std_score
        return st.n_cov >= min_reads_std ? round(_sample_std(st.m2_score, st.n_cov), digits = 5) : NaN
    elseif track === :n_phased
        return st.n_phased >= Int32(1) ? Float64(st.n_phased) : NaN
    elseif track === :n_cov
        return st.n_cov >= Int32(1) ? Float64(st.n_cov) : NaN
    else
        return NaN
    end
end

@inline function _write_bg_span(io::IO, chrom::String, start0::Int, end0::Int, val::Float64, is_int_track::Bool)
    if is_int_track
        @printf(io, "%s\t%d\t%d\t%d\n", chrom, start0, end0, round(Int, val))
    elseif abs(val - round(val, digits = 2)) < 1e-7
        @printf(io, "%s\t%d\t%d\t%.2f\n", chrom, start0, end0, val)
    else
        @printf(io, "%s\t%d\t%d\t%.5f\n", chrom, start0, end0, val)
    end
end

"""
    _flush_chrom_bedgraphs!(ios, tracks, chrom, chrom_len, step_bp, chrom_buf, n_bins; min_reads=3, merge_adjacent=true)

Writes non-empty bins for `chrom` across all active `tracks` in 0-based half-open UCSC bedGraph format,
merging adjacent bins with identical rounded values for compact output and fast `bedGraphToBigWig` conversion.
"""
function _flush_chrom_bedgraphs!(
    ios::Dict{Symbol, IOStream},
    tracks::Tuple{Vararg{Symbol}},
    chrom::String,
    chrom_len::Int,
    step_bp::Int,
    chrom_buf::VectorBuffer{NRLBinStat},
    n_bins::Int;
    min_reads::Int = 3,
    merge_adjacent::Bool = true
)
    min_r     = Int32(max(1, min_reads))
    min_r_std = Int32(max(2, min_reads))

    for tr in tracks
        io = ios[tr]
        is_int = (tr === :n_phased || tr === :n_cov)
        run_open = false
        run_start = 0
        run_end   = 0
        run_val   = NaN

        @inbounds for b in 1:n_bins
            s0 = (b - 1) * step_bp
            s0 >= chrom_len && break
            e0 = min(chrom_len, b * step_bp)
            val = _extract_bin_track_val(chrom_buf[b], tr, min_r, min_r_std)

            if isfinite(val)
                if merge_adjacent && run_open && e0 > run_start && s0 == run_end && val == run_val
                    run_end = e0
                else
                    if run_open
                        _write_bg_span(io, chrom, run_start, run_end, run_val, is_int)
                    end
                    run_open  = true
                    run_start = s0
                    run_end   = e0
                    run_val   = val
                end
            elseif run_open
                _write_bg_span(io, chrom, run_start, run_end, run_val, is_int)
                run_open = false
            end
        end

        if run_open
            _write_bg_span(io, chrom, run_start, run_end, run_val, is_int)
        end
    end
    return nothing
end

"""
    write_nrl_tracks(bams, outprefix; kwargs...) -> NamedTuple

Streams one or more indexed BAM/CRAM files read-by-read across the genome, computes sliding-window
local NRL and phasing score on a `step_bp` grid, writes UCSC `.bedGraph` tracks, and converts them
to `.bw` BigWig files via `bedGraphToBigWig` (unless `bigwig = false` or `bedGraphToBigWig` is not on `PATH`).

### Keyword Arguments
- `chrom_sizes = nothing`: Optional path to a `chrom.sizes` file or `Dict{String, Int}` (inferred from BAM header if omitted).
- `tracks = (:mean_nrl, :std_nrl, :mean_score, :std_score)`: Subset of `(:mean_nrl, :std_nrl, :mean_score, :std_score, :n_phased, :n_cov)`.
- `feature::Symbol = :mod_6mA`: Signal channel (`:mod_6mA`, `:fire`, `:linker`, `:fire_elem`, `:nuc`, `:mod_5mC`).
- `window_bp::Int = 2000`: Sliding autocorrelation window width (bp).
- `step_bp::Int = 100`: Genomic bin / step size (bp).
- `edge_pad_bp::Int = 500`: Minimum distance from either end of a read to evaluate a window center (bp).
- `dx::Int = 4`: Internal spatial binning resolution (bp) for read autocorrelation.
- `min_lag_bp::Int = 70`, `max_lag_bp::Int = 900`, `lag_decay_bp::Real = 500.0`: Autocorrelation lag range & Blackman–Tukey decay.
- `kernel::Symbol = :tricube`: Window taper (`:tricube`, `:hann`, `:boxcar`, `:gaussian`).
- `lobe_half_width::Real = 15.0`, `despike::Bool = true`, `smooth_bw::Real = 1.2`: Per-read mode extraction & trajectory stabilization.
- `min_phasing_score::Real = 0.0`, `max_std_nrl::Real = 18.0`, `min_valid_windows::Int = 3`: Filtering for `mean_nrl` / `std_nrl` accumulation (`mean_score` / `std_score` always track all covered windows).
- `min_reads::Int = 3`: Minimum reads in a genomic bin required to emit a value (`max(2, min_reads)` for `std` tracks).
- `mod_6mA_thresh::Real = 0.10`, `prob_thresh::Int = 230`: Read-level modification QC thresholds.
- `chroms = nothing`, `skip_alt::Bool = true`: Restrict to specific chromosomes or skip alt/decoy/mitochondrial contigs.
- `bigwig::Bool = true`, `keep_bedgraph::Bool = false`, `bedgraphtobigwig::AbstractString = "bedGraphToBigWig"`: BigWig conversion controls.
- `parallel::Bool = true`: Process chromosomes in parallel across `Threads.nthreads()` when multiple Julia threads are active.
"""
function write_nrl_tracks(
    bams::Union{AbstractString, AbstractVector{<:AbstractString}},
    outprefix::AbstractString;
    chrom_sizes::Union{Nothing, AbstractString, AbstractDict{<:AbstractString, <:Integer}} = nothing,
    tracks = DEFAULT_NRL_TRACKS,
    feature::Symbol = :mod_6mA,
    window_bp::Int = 2000,
    step_bp::Int = 100,
    edge_pad_bp::Int = 500,
    dx::Int = 4,
    min_lag_bp::Int = 70,
    max_lag_bp::Int = 900,
    lag_decay_bp::Real = 500.0,
    min_nrl::Real = 140.0,
    max_nrl::Real = 240.0,
    nrl_step::Real = 1.0,
    kernel::Symbol = :tricube,
    lobe_half_width::Real = 15.0,
    power::Real = 2.0,
    despike::Bool = true,
    smooth_bw::Real = 1.2,
    min_active_bins::Int = 6,
    min_phasing_score::Real = 0.0,
    max_std_nrl::Real = 18.0,
    min_valid_windows::Int = 3,
    min_reads::Int = 3,
    mod_6mA_thresh::Real = 0.10,
    prob_thresh::Int = 230,
    weight_fire::Real = 1.0,
    weight_linker::Real = 1.0,
    weight_nuc::Real = 0.0,
    weight_mod::Real = 1.0,
    chroms::Union{Nothing, AbstractVector{<:AbstractString}} = nothing,
    skip_alt::Bool = true,
    merge_adjacent::Bool = true,
    bigwig::Bool = true,
    keep_bedgraph::Bool = false,
    bedgraphtobigwig::AbstractString = "bedGraphToBigWig",
    parallel::Bool = true
)
    t_start = time()
    bam_files = bams isa AbstractString ? String[String(bams)] : String[String(b) for b in bams]
    isempty(bam_files) && throw(ArgumentError("At least one BAM/CRAM file must be provided."))
    for bf in bam_files
        isfile(bf) || error("BAM/CRAM file not found: $bf")
    end

    track_tuple = Tuple(Symbol(t) for t in tracks)
    isempty(track_tuple) && throw(ArgumentError("`tracks` cannot be empty."))
    for tr in track_tuple
        haskey(_TRACK_SUFFIX, tr) || throw(ArgumentError("Unknown track :$tr. Valid tracks: $(ALL_NRL_TRACKS)"))
    end

    outdir = dirname(outprefix)
    !isempty(outdir) && mkpath(outdir)

    # 1. Resolve chromosome names and lengths
    r0 = open(HTSFileReader, first(bam_files))
    bam_chroms = Set(values(referencedict(r0)))
    close(r0)

    user_chrom_sizes_file = chrom_sizes isa AbstractString ? String(chrom_sizes) : nothing
    sizes_dict = if chrom_sizes isa AbstractString
        load_chrom_sizes(chrom_sizes)
    elseif chrom_sizes isa AbstractDict
        Dict{String, Int}(String(k) => Int(v) for (k, v) in chrom_sizes)
    else
        _infer_bam_chrom_sizes(first(bam_files))
    end

    target_chroms = if !isnothing(chroms)
        String[String(c) for c in chroms if String(c) in bam_chroms]
    elseif !isempty(sizes_dict)
        String[c for c in keys(sizes_dict) if c in bam_chroms && (!skip_alt || !_is_alt_or_decoy_chrom(c))]
    else
        String[c for c in bam_chroms if !skip_alt || !_is_alt_or_decoy_chrom(c)]
    end

    # Sort lexicographically (LC_COLLATE=C byte order) so bedGraphs are ready for bedGraphToBigWig without external sort
    sort!(target_chroms, lt = isless)
    isempty(target_chroms) && error("No matching target chromosomes found in BAM header.")

    n_threads = (parallel && length(target_chroms) > 1) ? min(Threads.nthreads(), length(target_chroms)) : 1
    bw_bin_path = bigwig ? Sys.which(bedgraphtobigwig) : nothing
    if bigwig && isnothing(bw_bin_path) && isfile(bedgraphtobigwig)
        bw_bin_path = String(bedgraphtobigwig)
    end
    do_bigwig = bigwig && !isnothing(bw_bin_path)

    smglog("Streaming Local NRL Tracks")
    smglog("  Inputs              : ", join(bam_files, ", "))
    smglog("  Output prefix       : ", outprefix)
    smglog("  Chromosomes         : ", length(target_chroms), " (", first(target_chroms), " .. ", last(target_chroms), ")")
    smglog("  Feature / Grid      : ", feature, " | window=", window_bp, "bp, step=", step_bp, "bp, edge_pad=", edge_pad_bp, "bp, dx=", dx, "bp")
    smglog("  Filters             : min_reads=", min_reads, ", min_score=", min_phasing_score, ", max_std_nrl=", max_std_nrl, ", smooth_bw=", smooth_bw)
    smglog("  Tracks              : ", join(track_tuple, ", "))
    smglog("  Threads             : ", n_threads)
    if bigwig && !do_bigwig
        smglog("  BigWig conversion   : bedGraphToBigWig not found on PATH; keeping .bedGraph outputs")
    else
        smglog("  BigWig conversion   : ", do_bigwig ? bw_bin_path : "disabled (--no_bigwig)")
    end

    bg_paths = Dict{Symbol, String}(
        tr => string(outprefix, ".", _TRACK_SUFFIX[tr], ".bedGraph") for tr in track_tuple
    )
    observed_max_bp = Dict{String, Int}(c => get(sizes_dict, c, 0) for c in target_chroms)

    need_fire_aux = (feature === :fire || feature === :fire_elem || feature === :linker || feature === :nuc)

    # Helper to stream a single chromosome into `chrom_buf` and return `(n_bins_used, observed_chrom_len, n_reads_used)`
    function _process_one_chrom!(
        chr::String,
        readers::Vector{HTSFileReader},
        recorddata,
        sws::NRLStreamWorkspace,
        chrom_buf::VectorBuffer{NRLBinStat}
    )::Tuple{Int, Int, Int}
        known_len = get(sizes_dict, chr, 0)
        query_len = known_len > 0 ? known_len : Int(typemax(Int32) - 1)
        max_bins  = known_len > 0 ? cld(known_len, step_bp) : typemax(Int)

        if known_len > 0
            setlength!(chrom_buf, max_bins)
            fill!(chrom_buf, NRLBinStat())
        else
            setlength!(chrom_buf, 0)
        end

        max_seen_rp = known_len
        reads_used  = 0

        for rdr in readers
            for record in eachintersection(rdr, chr, 1:query_len)
                validflag(record) || continue
                processread!(record, recorddata) || continue
                rp = SMGReader.rightposition(recorddata)
                if known_len == 0 && rp > max_seen_rp
                    max_seen_rp = rp
                end
                used = accumulate_record_nrl!(
                    chrom_buf, sws, record, recorddata;
                    max_chrom_bins    = max_bins,
                    feature           = feature,
                    window_bp         = window_bp,
                    step_bp           = step_bp,
                    edge_pad_bp       = edge_pad_bp,
                    prob_thresh       = prob_thresh,
                    mod_6mA_thresh    = Float64(mod_6mA_thresh),
                    weight_fire       = Float64(weight_fire),
                    weight_linker     = Float64(weight_linker),
                    weight_nuc        = Float64(weight_nuc),
                    weight_mod        = Float64(weight_mod),
                    power             = Float64(power),
                    lobe_half_width   = Float64(lobe_half_width),
                    despike           = despike,
                    smooth_bw         = Float64(smooth_bw),
                    min_active_bins   = min_active_bins,
                    min_phasing_score = Float64(min_phasing_score),
                    max_std_nrl       = Float64(max_std_nrl),
                    min_valid_windows = min_valid_windows
                )
                reads_used += used
            end
        end

        eff_len = known_len > 0 ? known_len : max_seen_rp
        n_bins_used = min(length(chrom_buf), eff_len > 0 ? cld(eff_len, step_bp) : 0)
        return (n_bins_used, eff_len, reads_used)
    end

    total_reads_used = Threads.Atomic{Int}(0)

    if n_threads == 1
        max_init_len = isempty(sizes_dict) ? 250_000_000 : maximum(get(sizes_dict, c, 0) for c in target_chroms)
        chrom_buf = VectorBuffer{NRLBinStat}(max(1024, cld(max_init_len, step_bp)))
        sws = NRLStreamWorkspace(;
            dx = dx, window_bp = window_bp, min_lag_bp = min_lag_bp, max_lag_bp = max_lag_bp,
            lag_decay_bp = lag_decay_bp, min_nrl = min_nrl, max_nrl = max_nrl, nrl_step = nrl_step,
            kernel = kernel
        )
        readers = HTSFileReader[open(HTSFileReader, bf) for bf in bam_files]
        recorddata = need_fire_aux ? StencillingData(AuxMapModFire()) : StencillingData(AuxMapMod())
        ios = Dict{Symbol, IOStream}(tr => open(bg_paths[tr], "w") for tr in track_tuple)

        try
            for chr in target_chroms
                t_chr = time()
                n_bins_used, eff_len, n_used = _process_one_chrom!(chr, readers, recorddata, sws, chrom_buf)
                observed_max_bp[chr] = eff_len
                Threads.atomic_add!(total_reads_used, n_used)
                if n_bins_used > 0 && eff_len > 0
                    _flush_chrom_bedgraphs!(
                        ios, track_tuple, chr, eff_len, step_bp, chrom_buf, n_bins_used;
                        min_reads = min_reads, merge_adjacent = merge_adjacent
                    )
                end
                smglog("  Finished ", chr, " (", n_used, " reads) in ", round(time() - t_chr, digits = 1), "s")
            end
        finally
            for io in values(ios)
                close(io)
            end
            for rdr in readers
                close(rdr)
            end
        end
    else
        # Multi-threaded chromosome queue (heaviest chromosomes scheduled first for load balance, concatenated in LC_COLLATE=C order)
        tmp_dir = mktempdir(isempty(outdir) ? "." : outdir; prefix = ".nrltrack_tmp_")
        sched_order = sortperm(target_chroms, by = c -> get(sizes_dict, c, 100_000_000), rev = true)
        next_job = Threads.Atomic{Int}(1)
        eff_lens = zeros(Int, length(target_chroms))

        try
            @sync for _ in 1:n_threads
                Threads.@spawn begin
                    sws_t = NRLStreamWorkspace(;
                        dx = dx, window_bp = window_bp, min_lag_bp = min_lag_bp, max_lag_bp = max_lag_bp,
                        lag_decay_bp = lag_decay_bp, min_nrl = min_nrl, max_nrl = max_nrl, nrl_step = nrl_step,
                        kernel = kernel
                    )
                    chrom_buf_t = VectorBuffer{NRLBinStat}(1024)
                    readers_t = HTSFileReader[open(HTSFileReader, bf) for bf in bam_files]
                    rd_t = need_fire_aux ? StencillingData(AuxMapModFire()) : StencillingData(AuxMapMod())

                    try
                        while true
                            j = Threads.atomic_add!(next_job, 1)
                            j > length(sched_order) && break
                            c_idx = sched_order[j]
                            chr = target_chroms[c_idx]
                            t_chr = time()

                            n_bins_used, eff_len, n_used = _process_one_chrom!(chr, readers_t, rd_t, sws_t, chrom_buf_t)
                            eff_lens[c_idx] = eff_len
                            Threads.atomic_add!(total_reads_used, n_used)

                            if n_bins_used > 0 && eff_len > 0
                                tmp_ios = Dict{Symbol, IOStream}(
                                    tr => open(joinpath(tmp_dir, string(c_idx, "_", tr, ".bg")), "w") for tr in track_tuple
                                )
                                try
                                    _flush_chrom_bedgraphs!(
                                        tmp_ios, track_tuple, chr, eff_len, step_bp, chrom_buf_t, n_bins_used;
                                        min_reads = min_reads, merge_adjacent = merge_adjacent
                                    )
                                finally
                                    for io in values(tmp_ios)
                                        close(io)
                                    end
                                end
                            end
                            smglog("  Finished ", chr, " (", n_used, " reads) in ", round(time() - t_chr, digits = 1), "s")
                        end
                    finally
                        for rdr in readers_t
                            close(rdr)
                        end
                    end
                end
            end

            for (c_idx, chr) in enumerate(target_chroms)
                observed_max_bp[chr] = eff_lens[c_idx]
            end

            # Concatenate per-chromosome bedGraphs in strict lexicographical chromosome order
            copy_buf = Vector{UInt8}(undef, 4 * 1024 * 1024)
            for tr in track_tuple
                open(bg_paths[tr], "w") do out_io
                    for c_idx in 1:length(target_chroms)
                        part_file = joinpath(tmp_dir, string(c_idx, "_", tr, ".bg"))
                        isfile(part_file) || continue
                        open(part_file, "r") do in_io
                            while !eof(in_io)
                                nb = readbytes!(in_io, copy_buf)
                                nb > 0 && unsafe_write(out_io, pointer(copy_buf), nb)
                            end
                        end
                    end
                end
            end
        finally
            rm(tmp_dir; recursive = true, force = true)
        end
    end

    # 3. Convert bedGraph -> BigWig via bedGraphToBigWig when enabled & available
    bw_paths = Dict{Symbol, String}()
    if do_bigwig
        cs_file = user_chrom_sizes_file
        wrote_temp_cs = false
        if isnothing(cs_file)
            cs_file = string(outprefix, ".tmp.chrom.sizes")
            wrote_temp_cs = true
            open(cs_file, "w") do io
                for chr in target_chroms
                    len = max(get(sizes_dict, chr, 0), get(observed_max_bp, chr, 0))
                    len > 0 && @printf(io, "%s\t%d\n", chr, len)
                end
            end
        end

        try
            for tr in track_tuple
                bg_f = bg_paths[tr]
                bw_f = string(outprefix, ".", _TRACK_SUFFIX[tr], ".bw")
                if filesize(bg_f) > 0
                    smglog("  Converting ", basename(bg_f), " -> ", basename(bw_f))
                    run(`$(bw_bin_path) $bg_f $cs_file $bw_f`)
                    bw_paths[tr] = bw_f
                    !keep_bedgraph && rm(bg_f; force = true)
                else
                    smglog("  Skipping BigWig for empty track: ", basename(bg_f))
                end
            end
        finally
            wrote_temp_cs && !isnothing(cs_file) && rm(cs_file; force = true)
        end
    end

    out_files = do_bigwig && !keep_bedgraph ? bw_paths : bg_paths
    smglog("Completed Local NRL tracks (", total_reads_used[], " reads) in ", round(time() - t_start, digits = 1), "s")
    return (;
        files = out_files,
        bedgraph_files = bg_paths,
        bigwig_files = bw_paths,
        total_reads = total_reads_used[],
        chroms = target_chroms
    )
end
