# Draws the calibrated tau scans of scripts/filter_scan.jl in the style of the paper figures.
# Top row: false-positive rate f(p <= 0.05) of the noise-only mocks against tau (grey band: 0.05 +- 3
# sigma binomial); filled markers where the calibration marks tau as calibrated, open ones where not.
# Bottom row: fraction of mocks in which the injected 3 sigma axion line has p <= 0.05.
# One column per spectrum (paper mock first, then each measured spectrum).
#
# usage: julia --project=plots plots/scripts/plot_filter_scan.jl [data_dir] [out_dir]
#        defaults: results/data/filterscan, results/paperplots; writes filterscan.pdf and filterscan.png

using MadmaxRuns, MadmaxRunsPlots, CairoMakie
const MP = MadmaxRunsPlots

datadir = length(ARGS) >= 1 ? ARGS[1] : joinpath("results", "data", "filterscan")
outdir = length(ARGS) >= 2 ? ARGS[2] : joinpath("results", "paperplots")
isdir(datadir) || error("no filter scans in $datadir; run scripts/filter_scan.jl first")

# file name: <label>_<kind>_<n>_<m>.jls
runs = Dict{String,Vector{Any}}()
for f in sort(readdir(datadir))
    endswith(f, ".jls") || continue
    p = split(f[1:end-4], '_')
    length(p) >= 4 || continue
    label = join(p[1:end-3], '_'); kind, n, m = p[end-2], parse(Int, p[end-1]), parse(Int, p[end])
    r = MadmaxRuns.load_result(joinpath(datadir, f))
    (r.calibration === nothing || r.calibration.scan === nothing) && continue
    cal = r.calibration
    tmpl = cal.bkg_model == :paper ? "Eq. (27) background" :
           (hasproperty(cal, :template) && cal.template !== nothing ? "template SG($(cal.template[1]),$(cal.template[2]))" : "template: own filter")
    push!(get!(runs, label, Any[]), (; kind, n, m, s = cal.scan, err = cal.fp05_err, nbkg = cal.nbkg, tmpl))
end
isempty(runs) && error("no calibrated tau scans found in $datadir")
labels = sort(collect(keys(runs)); by = l -> (l != "paper_mock", l))

fname(r) = "$(r.kind)($(r.n),$(r.m))"
allf = unique(vcat([[fname(r) for r in runs[l]] for l in labels]...))
order(f) = (startswith(f, "SGW") ? 1 : 0, parse(Int, split(f[findfirst('(', f)+1:end-1], ',')[1]), -parse(Int, split(f[1:end-1], ',')[2]))
allf = sort(allf; by = order)
cols = [MP.GREY, MP.BLUE, MP.ORANGE, MP.GREEN, MP.RED, MP.PURPLE, MP.LIGHTVIOLET, MP.MIDGREY, :black,
        Makie.wong_colors()...]
mks = [:circle, :rect, :utriangle, :dtriangle, :diamond, :cross, :xcross, :star5, :hexagon, :pentagon,
       :ltriangle, :rtriangle, :star4, :star6, :circle, :rect]
style = Dict(f => (cols[mod1(i, length(cols))], mks[mod1(i, length(mks))]) for (i, f) in enumerate(allf))
title(l) = l == "paper_mock" ? "paper mock spectrum" : l

set_theme!(paper_theme())
fig = Figure(size = (360 * length(labels), 430 + 12 * cld(length(allf), 8)))
for (j, l) in enumerate(labels)
    rs = sort(runs[l]; by = r -> order(fname(r)))
    err = maximum(r.err for r in rs)
    ax = Axis(fig[1, j]; xscale = log10, yscale = log10, ylabel = j == 1 ? L"f(p \leq 0.05),\ \mathrm{no\ signal}" : "",
              title = title(l) * " ($(maximum(r.nbkg for r in rs)) mocks, $(only(unique(r.tmpl for r in rs))))", xticklabelsvisible = false)
    bx = Axis(fig[2, j]; xscale = log10, xlabel = L"\tau", ylabel = j == 1 ? L"f(p \leq 0.05),\ 3\sigma\ \mathrm{axion}" : "")
    band!(ax, [1e-10, 1.0], fill(0.05 - 3err, 2), fill(0.05 + 3err, 2); color = (:grey80, 0.6))
    hlines!(ax, [0.05]; color = MP.MIDGREY, linestyle = :dot, linewidth = 0.8)
    for r in rs
        c, mk = style[fname(r)]; s = r.s
        fp = max.(s.fp_tau, 0.016)
        lines!(ax, s.taus, fp; color = c, linewidth = 1.1)
        scatter!(ax, s.taus, fp; color = [v ? c : :white for v in s.valid], strokecolor = c, strokewidth = 0.9,
                 marker = mk, markersize = 6)
        lines!(bx, s.taus, s.tp_tau; color = c, linewidth = 1.1, label = fname(r))
        scatter!(bx, s.taus, s.tp_tau; color = c, marker = mk, markersize = 5)
        if hasproperty(s, :fp_mc_tau)            # Monte Carlo p (H0^filt null), dashed
            lines!(ax, s.taus, max.(s.fp_mc_tau, 0.016); color = c, linewidth = 1.0, linestyle = :dash)
            lines!(bx, s.taus, s.tp_mc_tau; color = c, linewidth = 1.0, linestyle = :dash)
        end
    end
    ylims!(ax, 0.015, 1.4); ylims!(bx, -0.02, 1.05)
    for a in (ax, bx)
        xlims!(a, 4e-10, 0.5)
        a.xticks = ([1e-9, 1e-7, 1e-5, 1e-3, 1e-1], [L"10^{-9}", L"10^{-7}", L"10^{-5}", L"10^{-3}", L"10^{-1}"])
    end
    ax.yticks = ([0.02, 0.05, 0.1, 0.2, 0.5, 1], ["0.02", "0.05", "0.1", "0.2", "0.5", "1"])
    text!(ax, 0.965, 0.965; text = "(" * string('a' + 2(j - 1)) * ")", space = :relative, align = (:right, :top), fontsize = 10)
    text!(bx, 0.035, 0.05; text = "(" * string('b' + 2(j - 1)) * ")", space = :relative, align = (:left, :bottom), fontsize = 10)
    linkxaxes!(ax, bx)
end
elems = [[LineElement(color = style[f][1], linewidth = 1.1), MarkerElement(color = style[f][1], marker = style[f][2], markersize = 6)] for f in allf]
Legend(fig[3, :], elems, allf; orientation = :horizontal, nbanks = cld(length(allf), 8), labelsize = 8.5, tellheight = true)
Label(fig[4, :], L"solid: $p$ from $P_{\mathcal{K}}$ (filled: $\tau$ calibrated, open: not calibrated);  dashed: Monte Carlo $p$ from $\mathcal{H}_0^{\mathrm{filt}}$;  band: $0.05 \pm 3\sigma$"; fontsize = 8.5, color = MP.GREY)
rowgap!(fig.layout, 4)
path = MP.savefig(fig, outdir, "filterscan")
println("wrote ", path, " and the PNG next to it")
