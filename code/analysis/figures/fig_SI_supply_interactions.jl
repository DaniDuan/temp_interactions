## SI (few supplied resources): effective interactions in chemostat communities supplied with all 50 resources (run set chemo), half of them
## (chemo_sup25), the five resources of the first guild (chemo_sup5) or a single resource (chemo_sup1), with the same total supply
## (cluster/run_sets.jl). Panels: (a) mean αii, (b) mean αj≠i, (c) mean αij/αii, (d) fraction of facilitative interactions (αij > 0)
## among pairs of surviving species; mean ± SE across communities; |α| > α_MAX or mean R* > R_MAX dropped (common.jl).
## Data: ../data/<set>/summary_stability_survivors.jld2 (analysis/process_div_sta.jl) and summary_facil.jld2 (cluster/collect_facil.jl).
## Output: ../results/figures/alpha_supply_levels.pdf.  usage (from code/): include("analysis/figures/fig_SI_supply_interactions.jl")
include(joinpath(@__DIR__, "common.jl"))
supply_sets = [("chemo", "All 50 resources", :black), ("chemo_sup25", "Half (25 resources)", "#376298"),
               ("chemo_sup5", "One guild (5 resources)", "#E4A33A"), ("chemo_sup1", "Single resource", "#9A2B1A")]
facil_file(set) = joinpath(data_dir(set), "summary_facil.jld2")   # cluster/collect_facil.jl
function supply_curves(set)
    d = load_vars(check_file(survivors_file(set)), :mii_collect_1, :mij_collect_1, :mratio_collect_1, :maxabsα_collect_1, :meanR_collect_1)
    keep(t, c) = isfinite(d.maxabsα_collect_1[t][c]) && d.maxabsα_collect_1[t][c] <= α_MAX && !(d.meanR_collect_1[t][c] > R_MAX)
    out = Dict{Symbol, Tuple{Vector{Float64}, Vector{Float64}}}()
    fa = load(check_file(facil_file(set)), "facil_sur_collect_1")
    length(fa[1]) == length(d.mii_collect_1[1]) || error("$(set): summary_facil and the survivors summary have different numbers of communities")
    for key in (:mii_collect_1, :mij_collect_1, :mratio_collect_1, :facil)
        x = key == :facil ? fa : getfield(d, key)
        out[key] = mean_se_T([[keep(t, c) ? x[t][c] : NaN for c in eachindex(x[t])] for t in eachindex(x)])
    end
    n_drop = sum(t -> count(c -> !keep(t, c), eachindex(d.maxabsα_collect_1[t])), eachindex(d.maxabsα_collect_1))
    println(rpad(set, 12), " communities: ", length(d.mii_collect_1[1]), "; dropped community × T cases: ", n_drop,
            "; αij/αii lowest at ", Temp_rich[argmin(replace(out[:mratio_collect_1][1], NaN => Inf))], " °C; facilitative fraction at 0/15/30 °C: ", round.(out[:facil][1][[1, 16, 31]], digits = 3))
    return out
end
f = Figure(fontsize = 35, size = (2000, 1500));
labs = [L"\overline{α_{ii}}", L"\overline{α_{j≠i}}", L"\overline{α_{ij}/α_{ii}}", "Fraction of facilitative interactions\n(all and half of the resources)"]
axs = [Axis(f[(k-1) ÷ 2 + 1, (k-1) % 2 + 1], xlabel = "Temperature (°C)", ylabel = labs[k], ylabelsize = k == 4 ? 36 : 45, ygridvisible = false, xgridvisible = false) for k in 1:4]
for k in 1:4; Label(f[(k-1) ÷ 2 + 1, (k-1) % 2 + 1, TopLeft()], "($('a' + k - 1))", font = :bold, padding = (0, 10, 10, 0)); end
## (d): one guild and single resource on a second (right) y-axis, as their fractions are several times larger
ax_d2 = Axis(f[2, 2], yaxisposition = :right, ylabel = "Fraction of facilitative interactions\n(one guild and single resource)", ylabelsize = 36,
             ygridvisible = false, xgridvisible = false, backgroundcolor = :transparent)
hidexdecorations!(ax_d2); hidespines!(ax_d2, :l, :t, :b); linkxaxes!(axs[4], ax_d2)
second_axis = Set(["chemo_sup5", "chemo_sup1"])
for (set, lab, col) in supply_sets
    cv = supply_curves(set)
    for (ax, key) in zip(axs, (:mii_collect_1, :mij_collect_1, :mratio_collect_1, :facil))
        key == :facil && set in second_axis && (ax = ax_d2)
        m, e = cv[key]; ok = isfinite.(m) .& isfinite.(e)
        band!(ax, Temp_rich[ok], (m .- e)[ok], (m .+ e)[ok], color = (col, 0.25))
        lines!(ax, Temp_rich[ok], m[ok], color = col, linewidth = 4, label = lab)
    end
end
axislegend(axs[1], position = :lb, framevisible = false, labelsize = 28)
save_fig("alpha_supply_levels", f)
