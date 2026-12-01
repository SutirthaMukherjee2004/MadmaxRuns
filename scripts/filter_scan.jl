include(joinpath(@__DIR__, "run_pipeline.jl"))

const DEFAULT_FILTERS = "SG:4:64,SG:4:32,SG:6:64,SG:6:48,SG:6:32,SG:8:64,SG:8:48,SGW:8:64"
const DEFAULT_TAUS = "1e-9,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3,1e-2,0.05,0.2"

function parse_filters(s)
    out = Tuple{String,Int,Int}[]
    for f in split(s, ',')
        p = split(f, ':')
        length(p) == 3 && p[1] in ("SG", "SGW") ||
            throw(ArgumentError("filters must be kind:n:m separated by commas, e.g. SG:6:32,SGW:8:64; got '$f'"))
        push!(out, (String(p[1]), parse(Int, p[2]), parse(Int, p[3])))
    end
    return out
end

function filter_scan_main(args)
    kw = Dict{String,String}()
    for a in args
        occursin('=', a) || throw(ArgumentError("expected key=value, got '$a'"))
        k, v = split(a, '='; limit = 2); kw[k] = v
    end
    allowed = ("input", "label", "filters", "taus", "nbkg", "template", "model", "level", "mock", "output_root", "seed")
    for k in keys(kw)
        k in allowed || throw(ArgumentError("unknown option '$k'"))
    end
    g(k, d) = haskey(kw, k) ? kw[k] : d
    root = g("output_root", "results")
    filters = parse_filters(g("filters", DEFAULT_FILTERS))
    taus = g("taus", DEFAULT_TAUS)
    tmin = minimum(parse.(Float64, split(taus, ',')))
    common = ["taus=$taus", "tau=$tmin", "nbkg=$(g("nbkg", "1000"))", "seed=$(g("seed", "2026"))", "output_root=$root"]
    outdir = joinpath(root, "data", "filterscan"); mkpath(outdir)
    spectra = Tuple{String,Vector{String}}[]
    bool_option(g("mock", "true")) &&
        push!(spectra, ("paper_mock", ["model=$(g("model", "hetero"))", "level=$(g("level", "0.05"))"]))
    if haskey(kw, "input")
        label = g("label", splitext(basename(kw["input"]))[1])
        spec = ["input=$(kw["input"])"]
        haskey(kw, "template") && push!(spec, "template=$(kw["template"])")
        push!(spectra, (label, spec))
    end
    isempty(spectra) && throw(ArgumentError("nothing to scan: give input= or keep mock=true"))
    for (label, spec) in spectra, (kind, n, m) in filters
        name = "$(label)_$(kind)_$(n)_$(m)"
        out = joinpath(outdir, name * ".jls")
        println("filter_scan: $name")
        Base.invokelatest(main, vcat(spec, common, ["kind=$kind", "n=$n", "m=$m", "out=$out",
                                 "log=$(joinpath(root, "logs", "filterscan_" * name * ".log"))"]))
    end
    println("filter_scan: results in $outdir; plot with julia --project=plots plots/scripts/plot_filter_scan.jl")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    filter_scan_main(ARGS)
end
