## SI structure robustness: minimal niche overlap and random (non-modular) uptake/leakage, both with ρ = -0.5, constant supply, L = 0.3.
## Per row: an example uptake matrix (species x resources) and mean αii, αj≠i (± SE) across temperature; the modular main run for reference
include(joinpath(@__DIR__, "common.jl"))
## mean ± SE of αii and αj≠i per temperature; the large arrays are freed before the next set is loaded
function mean_αs(s)
    d = load_vars(check_file(summary_file(s)), :all_ii_collect_1, :all_ij_collect_1)
    mask_bad_α!(d.all_ii_collect_1, d.all_ij_collect_1)   # drop communities with |α| > α_MAX (common.jl)
    out = (mean_se_T(d.all_ii_collect_1)..., mean_se_T(d.all_ij_collect_1)...)
    d = nothing; GC.gc()
    return out
end
rows = [("minoverlap", "Minimal niche overlap"), ("random", "Random uptake"), ("main", "Modular (main text)")]
f = Figure(fontsize = 30, size = (1500, 650 * length(rows)));
for (r, (s, title)) in enumerate(rows)
    u = example_params(s).u   # example community of this structure, normalised per species for display
    ax = Axis(f[r, 1], title = title, xlabel = "Resource", ylabel = "Species", yreversed = true)
    hm = heatmap!(ax, (u ./ sum(u, dims = 2))', colormap = Reverse(:grayC))
    Colorbar(f[r, 2], hm, label = "relative uptake", ticksvisible = false, ticklabelsvisible = false)
    ii, ii_e, ij, ij_e = mean_αs(s)
    ax = Axis(f[r, 3], title = title, xlabel = "Temperature (°C)", ylabel = "α")
    band!(ax, Temp_rich, ii .- ii_e, ii .+ ii_e, color = ("#FA8328", 0.2)); lines!(ax, Temp_rich, ii, color = ("#FA8328", 0.9), linewidth = 4, label = L"α_{ii}")
    band!(ax, Temp_rich, ij .- ij_e, ij .+ ij_e, color = ("#015845", 0.2)); lines!(ax, Temp_rich, ij, color = ("#015845", 0.9), linewidth = 4, label = L"α_{i≠j}")
    axislegend(ax, position = :lb)
    Label(f[r, 1, TopLeft()], "($('a' + 2(r-1)))"); Label(f[r, 3, TopLeft()], "($('a' + 2(r-1) + 1))")
end
colsize!(f.layout, 3, Relative(0.5))
f
save_fig("structure_minoverlap_random", f)
