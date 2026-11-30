using ArgParse

function banner()
    ### generated with https://patorjk.com/software/taag Future font
    s = """
    ======================================================================
    ┏━┓┏┳┓┏━╸┏━┓╺┳╸┏━┓╺┳╸┏━┓  ┏┓╻  
    ┗━┓┃┃┃┃╺┓┗━┓ ┃ ┣━┫ ┃ ┗━┓   ┃┃  
    ┗━┛╹ ╹┗━┛┗━┛ ╹ ╹ ╹ ╹ ┗━┛╹┗━┛┗━╸

    """
    println(s)
end

function parse_commandline(args::AbstractVector{<:AbstractString} = ARGS)
    s = ArgParseSettings(
        prog = "smgstats",
        description = "SMGStats: Single Molecule Genomics Statistics\nGlobal wrapper option: -t, --threads <N|auto> sets Julia thread count.",
        preformatted_description = true,
        help_width = 100
    )

    @add_arg_table! s begin
        "stats"
            action = :command
            help = "Run standard statistics"
        "coaccess"
            action = :command
            help = "Run coaccessibility analysis"
        "firecount"
            action = :command
            help = "Run fire counting"
        "diff"
            action = :command
            help = "Run differential accessibility analysis"
        "cluster"
            action = :command
            help = "Run stencil clustering on genomic regions"
        "report"
            action = :command
            help = "Generate HTML reports and interactive multi-region catalog for clustering results"
        "nrltrack"
            action = :command
            help = "Stream genome-wide single-molecule Local NRL and phasing score BigWig/bedGraph tracks"
    end

    @add_arg_table! s["stats"] begin
        "--config", "-c"
            help = "Configuration YAML file"
            required = true
        "--output", "-o"
            help = "Output directory (optional)"
            default = ""
        "bamfile"
            help = "BAM file"
            required = true
    end

    @add_arg_table! s["coaccess"] begin
        "--peaks", "-p"
            help = "Peaks BED file"
            required = true
        "--output", "-o"
            help = "Output file (TSV/CSV)"
            required = true
        "--chrom"
            help = "Chromosome column name"
            default = "chrom"
        "--start"
            help = "Start column name"
            default = "start"
        "--stop"
            help = "Stop column name"
            default = "stop"
        "files"
            nargs = '+'
            help = "BAM/CRAM files"
            required = true
    end

    @add_arg_table! s["firecount"] begin
        "--peaks", "-p"
            help = "Peaks BED file"
            required = true
        "--output", "-o"
            help = "Output file (TSV/CSV)"
            required = true
        "--chrom"
            help = "Chromosome column name"
            default = "chrom"
        "--start"
            help = "Start column name"
            default = "start"
        "--stop"
            help = "Stop column name"
            default = "stop"
        "files"
            nargs = '+'
            help = "BAM/CRAM files"
            required = true
    end

    @add_arg_table! s["diff"] begin
        "--peaks", "-p"
            help = "Peaks BED file"
            required = true
        "--output", "-o"
            help = "Output file (TSV/CSV)"
            required = true
        "--groupA", "-a"
            help = "Group A BAM files"
            nargs = '+'
            required = true
        "--groupB", "-b"
            help = "Group B BAM files"
            nargs = '+'
            required = false ### necessary apart from differential haplotype analysis
        "--method", "-m"
            help = "Statistical method: fisher, binomial_pooled, binomial_ref, all"
            default = "all"
        "--chrom"
            help = "Chromosome column name"
            default = "chrom"
        "--start"
            help = "Start column name"
            default = "start"
        "--stop"
            help = "Stop column name"
            default = "stop"
        "--mods"
            help = "Calculate total differential 6mA, 5mC, 5hmC modification over peak regions"
            action = :store_true
        "--hap"
            help = "Perform differential haplotype analysis on Group A files"
            action = :store_true
    end

    @add_arg_table! s["cluster"] begin
        "--peaks", "-p"
            help = "Peaks BED file"
            required = true
        "--output", "-o"
            help = "Output directory"
            required = true
        "--dw"
            help = "Window around peak to include (bp)"
            arg_type = Int
            default = 600
        "--features", "-f"
            help = "Comma separated list of features to cluster (e.g. fire,mod_6mA,mod_5mC,mod_5hmC)"
            default = "fire,mod_6mA"
        "--dx"
            help = "Spatial binning resolution (bp)"
            arg_type = Int
            default = 15
        "--smooth_sigma"
            help = "Gaussian smoothing sigma for the feature matrix"
            arg_type = Float64
            default = 0.0
        "--strictfirefeatures"
            help = "Number of bp that a read's FIRE features must exceed the cluster region, set to >= 1 ensures reads are annotated over cluster region"
            arg_type = Int
            default = 1
        "--unify_gc_strand"
            help = "Unify GC strand (true/false), true subtracts 1 from position of negative strand CpG so 5-CG-3/3-GC-5 align in coordinates"
            arg_type = Bool
            default = true
        "--ks"
            help = "K means cluster numbers to evaluate (comma separated ranges, e.g. '1:20,22:2:60')"
            default = "1:20,22:2:60"
        "--max_k_fraction"
            help = "Maximum candidate k as a fraction of total spanning reads N (floor(Int, N * max_k_fraction))"
            arg_type = Float64
            default = 0.65
        "--n_ils_restarts"
            help = "Number of iterated local search restarts"
            arg_type = Int
            default = 2
        "--n_restarts"
            help = "Number of random restarts"
            arg_type = Int
            default = 20
        "--random_seed_offset"
            help = "Random seed offset"
            arg_type = Int
            default = 0
        "--epochs"
            help = "Maximum epochs for ILS"
            arg_type = Int
            default = 1000
        "--rejection_neighbourhood_fraction"
            help = "Max consectuive rejections in hill climbing = rejection_neighbourhood_fraction*k*readdepth"
            arg_type = Float64
            default = 0.08
        "--max_rejections"
            help = "Maximum consecutive rejections in hillclimbing, only used in rejection_neighbourhood_fraction = 0"
            arg_type = Int
            default = 150
        "--maxiter"
            help = "Maximum iterations for kmeans"
            arg_type = Int
            default = 300
        "--linkage"
            help = "Hierarchical clustering linkage method (single, complete, average, etc.)"
            default = "single"
        "--logiter"
            help = "Log clustering iterations"
            action = :store_true
        "--label"
            help = "Label for output files"
            default = ""
        "--samples", "-s"
            help = "Optional comma-separated sample labels for each BAM/CRAM file (e.g. 'endo_as1,endo_as2,endo_wgs' or '050526=endo_as1,200126=endo_as2'); defaults to automatic Dorado/ONT directory sample detection"
            default = nothing
        "files"
            nargs = '+'
            help = "BAM/CRAM files"
            required = true
    end

    @add_arg_table! s["report"] begin
        "--input", "-i"
            help = "Input directory containing cluster .jld2 files, or a single .jld2 file (optional if rebuilding UI from existing catalog.json)"
            default = nothing
        "--output", "-o"
            help = "Output directory for HTML reports and master catalog"
            required = true
        "--exondata", "-e"
            help = "Path to exondata GTF (.gtf.gz) or arrow file for gene models and TSS distances"
            default = nothing
        "--peaks", "-p"
            help = "Optional target peaks BED/TSV file to supply PeakName and Category labels"
            default = nothing
        "--samples", "-s"
            help = "Optional comma-separated sample label overrides (e.g. '050526=endo_as1,200126=endo_as2,181225=endo_wgs' or 'endo_as1,endo_as2,endo_wgs')"
            default = nothing
        "--refresh_samples"
            help = "Only regenerate sample.svg and report.html for existing region reports (fast ~10x update after sample label changes)"
            action = :store_true
        "--longest_only"
            help = "Plot only the longest transcript model per gene"
            arg_type = Bool
            default = true
        "--no_reports"
            help = "Skip rendering individual region reports (only generate catalog index)"
            action = :store_true
        "--no_index"
            help = "Skip building master catalog index.html/catalog.json (only render region reports)"
            action = :store_true
        "--force"
            help = "Overwrite and regenerate existing HTML reports"
            action = :store_true
        "--workers", "-w"
            help = "Number of parallel OS worker processes to spawn for rendering region reports"
            arg_type = Int
            default = 1
        "--chunk"
            help = "1-based worker chunk index when splitting report rendering externally (1 <= chunk <= nchunks)"
            arg_type = Int
            default = 1
        "--nchunks"
            help = "Total number of chunks when splitting report rendering externally"
            arg_type = Int
            default = 1
        "--limit"
            help = "Limit number of regions to process (for testing)"
            arg_type = Int
            default = -1
        "--title"
            help = "Title for master catalog dashboard"
            default = "SMGStats Chromatin Cluster Catalog"
    end

    @add_arg_table! s["nrltrack"] begin
        "--output", "-o"
            help = "Output file prefix (e.g. 'out/sample' -> 'out/sample.mean_nrl.bw')"
            required = true
        "--chrom_sizes", "-g"
            help = "Optional UCSC chrom.sizes (or .fai) file for chromosome bounds and bedGraphToBigWig (inferred from BAM header if omitted)"
            default = nothing
        "--tracks"
            help = "Comma-separated tracks to emit: mean_nrl,std_nrl,mean_score,std_score,n_phased,n_cov"
            default = "mean_nrl,std_nrl,mean_score,std_score"
        "--feature", "-f"
            help = "Signal feature channel (mod_6mA, fire, linker, fire_elem, nuc, mod_5mC)"
            default = "mod_6mA"
        "--window_bp", "-w"
            help = "Local sliding autocorrelation window width (bp)"
            arg_type = Int
            default = 2000
        "--step_bp"
            help = "Genomic step / output bin width (bp)"
            arg_type = Int
            default = 100
        "--edge_pad"
            help = "Minimum distance from read start/end to evaluate a window center (bp)"
            arg_type = Int
            default = 500
        "--dx"
            help = "Internal spatial binning resolution for autocorrelation (bp)"
            arg_type = Int
            default = 4
        "--min_lag_bp"
            help = "Minimum autocorrelation lag (bp) to exclude intra-linker self-correlation"
            arg_type = Int
            default = 70
        "--max_lag_bp"
            help = "Maximum autocorrelation lag (bp)"
            arg_type = Int
            default = 900
        "--lag_decay_bp"
            help = "Blackman-Tukey exponential lag decay lengthscale (bp)"
            arg_type = Float64
            default = 500.0
        "--kernel"
            help = "Spatial window taper kernel (tricube, hann, boxcar, gaussian)"
            default = "tricube"
        "--lobe_half_width"
            help = "Half-width around spectral mode (bp) for local centroid and uncertainty"
            arg_type = Float64
            default = 15.0
        "--smooth_bw"
            help = "Trajectory Gaussian smoothing bandwidth along read in window steps (0.0 disables)"
            arg_type = Float64
            default = 1.2
        "--despike"
            help = "Apply 3-point median outlier filter to per-read mode trajectory (true/false)"
            arg_type = Bool
            default = true
        "--min_phasing_score"
            help = "Minimum window phasing score required to include a window in mean_nrl / std_nrl"
            arg_type = Float64
            default = 0.0
        "--max_std_nrl"
            help = "Maximum window NRL uncertainty (bp) allowed in mean_nrl / std_nrl"
            arg_type = Float64
            default = 18.0
        "--min_valid_windows"
            help = "Minimum phased windows on a read required to commit its NRL trajectory"
            arg_type = Int
            default = 3
        "--min_reads"
            help = "Minimum read count in a genomic bin required to emit a track value"
            arg_type = Int
            default = 3
        "--mod_6mA_thresh"
            help = "Maximum whole-read 6mA modification fraction (filters over-methylated artifacts)"
            arg_type = Float64
            default = 0.10
        "--prob_thresh"
            help = "Base modification probability threshold (0-255)"
            arg_type = Int
            default = 230
        "--chroms"
            help = "Optional comma-separated list of chromosomes to process (e.g. 'chr1,chr2,chr10')"
            default = nothing
        "--include_alt"
            help = "Include alt, decoy, unplaced, and mitochondrial contigs"
            action = :store_true
        "--no_bigwig"
            help = "Skip bedGraphToBigWig conversion and output .bedGraph files only"
            action = :store_true
        "--keep_bedgraph"
            help = "Retain intermediate .bedGraph files after BigWig conversion"
            action = :store_true
        "--bedgraphtobigwig"
            help = "Path or executable name for UCSC bedGraphToBigWig"
            default = "bedGraphToBigWig"
        "--no_parallel"
            help = "Disable multi-threaded chromosome processing"
            action = :store_true
        "files"
            nargs = '+'
            help = "Indexed BAM/CRAM file(s)"
            required = true
    end

    return parse_args(args, s)
end
