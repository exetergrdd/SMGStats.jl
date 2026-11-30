function default_config(genome)

    if gethostname() == "penrose"
        return "/penrose/projects/ont/scripts/smgstats/smgstats.config.$(genome).yaml"
    else
        error("Default not defined for $genomee")
    end

end

statreport(bamfile, genome="hg19"; yaml=default_config(genome), nr=-1) = runstats(bamfile, yaml, nr=nr)

function runstats(file, yaml; nr=-1, statdirfilename=false, outputdir="")

    start = time()

    if !isempty(outputdir)
        statdir = outputdir
    elseif statdirfilename
        statdir = string("stats_", join(split(basename(file), ".")[1:end-1], "."))
    else
        statdir = "stats"
    end


    #### print banner
    banner()
    smglog("File                   : ", file)
    smglog("YAML                   : ", yaml)

    ### this is all a bit unclean htsdata could be inferred from the auxmap
    auxmap = autodetectaux(file)

    if auxmap isa AuxMapModFire
        auxmap = AuxMapModFireQC()
    end
    analysis, statset, config = loadstatconfig(yaml, auxmap)

    ##### auto detect file details
    # htsdata = autodetecthtsdata(file) 
    if analysis == "stencilling"
        htsdata = StencillingData
    elseif analysis == "directrna"
        htsdata = DirectRNA
    else
        error("unrecognised analysis: $analysis")
    end

 

    mods = autodetectmods(file)
    recorddata = htsdata(auxmap)

    smglog("Analysis               : ", htsdata)
    smglog("Detected Aux map       : ", typeof(auxmap))
    smglog("Detected Modifications : ", mods)

    smglog("Config                 : ", yaml)
    smglog("Stats                  : ", replace(string(statset), "Tuple{" => "", "}" => ""))
    smglog("Outputdir              : ", statdir)

    if nr != -1
        smglog("Sampling               : ", nr, " reads")
    end



    if hasproperty(config, :MetaPlot)
        for mp in config.MetaPlot
            smglog("Metaplot               : ", mp.label, "\t: ", mp.width, " : ", mp.file)
        end
    end
    smglog("Calculating stats:")

    stats = calculatestats(file, statset, recorddata, mods; nr=nr, config=config)
    smglog("Writing Stats:")
    writeallstats(stats, bamfile=file, statdir=statdir)
    smglog("Generating Report:")
    stats = readstats(bamfile=file, statdir=statdir)
    reportfile = htmlreport(stats)
    smglog("Written Report    : ", reportfile)
    smglog("Complete in       : ", time() - start, " seconds")
end

function parse_ranges(s::String)
    res = Int[]
    for p in split(s, ',')
        p = strip(p)
        isempty(p) && continue
        if occursin(':', p)
            parts = split(p, ':')
            if length(parts) == 2
                append!(res, parse(Int, parts[1]):parse(Int, parts[2]))
            elseif length(parts) == 3
                append!(res, parse(Int, parts[1]):parse(Int, parts[2]):parse(Int, parts[3]))
            end
        else
            push!(res, parse(Int, p))
        end
    end
    return res
end

function run_cli(parsed_args::AbstractDict)::Cint
    cmd = parsed_args["%COMMAND%"]

    if cmd == "stats"
        opts = parsed_args["stats"]
        config = opts["config"]
        outputdir = opts["output"]
        bamfile = opts["bamfile"]
        
        runstats(bamfile, config, outputdir=outputdir)

    elseif cmd == "coaccess"
        opts = parsed_args["coaccess"]
        coaccess_wrapper(opts["files"], opts["peaks"], opts["output"];
                         chromlabel=Symbol(opts["chrom"]),
                         startlabel=Symbol(opts["start"]),
                         stoplabel=Symbol(opts["stop"]))

    elseif cmd == "firecount"
        opts = parsed_args["firecount"]
        countfire(opts["files"], opts["peaks"], opts["output"];
            chromlabel=Symbol(opts["chrom"]),
            startlabel=Symbol(opts["start"]),
            stoplabel=Symbol(opts["stop"]))
    
    elseif cmd == "diff"
        opts = parsed_args["diff"]
        
        # Parse method symbol
        method_str = opts["method"]
        method_sym = if method_str == "fisher"
            :fisher
        elseif method_str == "binomial_pooled"
            :binomial_pooled
        elseif method_str == "binomial_ref"
            :binomial_ref
        elseif method_str == "all"
            :all
        else
            error("Unknown method: $method_str. Options: fisher, binomial_pooled, binomial_ref, all")
        end
        
        bamsB_arg = isnothing(opts["groupB"]) ? String[] : string.(opts["groupB"])
        
        if opts["mods"]
            differentialaccessibility_mod_fire(opts["peaks"], string.(opts["groupA"]), bamsB_arg, opts["output"];
                     diff_by_hap=opts["hap"],
                     method=method_sym,
                     chromlabel=Symbol(opts["chrom"]),
                     startlabel=Symbol(opts["start"]),
                     stoplabel=Symbol(opts["stop"]))
        else
            differentialaccessibility(opts["peaks"], string.(opts["groupA"]), bamsB_arg, opts["output"];
                     method=method_sym,
                     chromlabel=Symbol(opts["chrom"]),
                     startlabel=Symbol(opts["start"]),
                     stoplabel=Symbol(opts["stop"]))
        end
    elseif cmd == "cluster"
        opts = parsed_args["cluster"]
        features = Tuple(Symbol.(strip.(split(opts["features"], ','))))
        ks = parse_ranges(opts["ks"])
        linkage_sym = Symbol(opts["linkage"])
        
        cluster_peaks(opts["peaks"], string.(opts["files"]), opts["output"];
            dw=opts["dw"],
            features=features,
            dx=opts["dx"],
            smooth_sigma=opts["smooth_sigma"],
            strictfirefeatures=opts["strictfirefeatures"],
            unify_gc_strand=opts["unify_gc_strand"],
            ks=ks,
            max_k_fraction=opts["max_k_fraction"],
            n_ils_restarts=opts["n_ils_restarts"],
            n_restarts=opts["n_restarts"],
            random_seed_offset=opts["random_seed_offset"],
            epochs=opts["epochs"],
            rejection_neighbourhood_fraction=opts["rejection_neighbourhood_fraction"],
            max_rejections=opts["max_rejections"],
            maxiter=opts["maxiter"],
            linkage=linkage_sym,
            logiter=opts["logiter"],
            label=opts["label"],
            samples=opts["samples"]
        )
    elseif cmd == "report"
        opts = parsed_args["report"]
        input_path = opts["input"]
        out_path = opts["output"]
        exondata_path = opts["exondata"]
        peak_path = opts["peaks"]
        samples_opt = opts["samples"]
        refresh_samples = opts["refresh_samples"]
        longest_only = opts["longest_only"]
        generate_reports = !opts["no_reports"]
        build_index = !opts["no_index"]
        skip_existing = !opts["force"]
        workers = opts["workers"]
        chunk = opts["chunk"]
        nchunks = opts["nchunks"]
        limit = opts["limit"] > 0 ? opts["limit"] : nothing
        title = opts["title"]

        if isnothing(input_path)
            rebuild_catalog_html(out_path; title=title)
        else
            build_cluster_catalog(input_path, out_path;
                exondata=exondata_path,
                peakfile=peak_path,
                longest_only=longest_only,
                generate_reports=generate_reports,
                build_index=build_index,
                skip_existing=skip_existing,
                samples=samples_opt,
                refresh_samples=refresh_samples,
                workers=workers,
                chunk=chunk,
                nchunks=nchunks,
                limit=limit,
                title=title
            )
        end
    elseif cmd == "nrltrack"
        opts = parsed_args["nrltrack"]
        tracks_tup = Tuple(Symbol(strip(t)) for t in split(opts["tracks"], ',') if !isempty(strip(t)))
        chroms_vec = isnothing(opts["chroms"]) ? nothing : String[String(strip(c)) for c in split(opts["chroms"], ',') if !isempty(strip(c))]

        write_nrl_tracks(
            string.(opts["files"]),
            opts["output"];
            chrom_sizes       = opts["chrom_sizes"],
            tracks            = tracks_tup,
            feature           = Symbol(opts["feature"]),
            window_bp         = opts["window_bp"],
            step_bp           = opts["step_bp"],
            edge_pad_bp       = opts["edge_pad"],
            dx                = opts["dx"],
            min_lag_bp        = opts["min_lag_bp"],
            max_lag_bp        = opts["max_lag_bp"],
            lag_decay_bp      = opts["lag_decay_bp"],
            kernel            = Symbol(opts["kernel"]),
            lobe_half_width   = opts["lobe_half_width"],
            smooth_bw         = opts["smooth_bw"],
            despike           = opts["despike"],
            min_phasing_score = opts["min_phasing_score"],
            max_std_nrl       = opts["max_std_nrl"],
            min_valid_windows = opts["min_valid_windows"],
            min_reads         = opts["min_reads"],
            mod_6mA_thresh    = opts["mod_6mA_thresh"],
            prob_thresh       = opts["prob_thresh"],
            chroms            = chroms_vec,
            skip_alt          = !opts["include_alt"],
            bigwig            = !opts["no_bigwig"],
            keep_bedgraph     = opts["keep_bedgraph"],
            bedgraphtobigwig  = opts["bedgraphtobigwig"],
            parallel          = !opts["no_parallel"]
        )
    end

    return 0
end

function julia_main(args::AbstractVector{<:AbstractString} = ARGS)::Cint
    banner()
    parsed_args = parse_commandline(args)
    return run_cli(parsed_args)
end
