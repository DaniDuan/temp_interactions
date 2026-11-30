## SI leakage levels: (a) αii, (b) αj≠i, (c) % facilitative αij, (d) αij/αii across temperature for L = 0.1, ..., 0.7
## (ρ = -0.5, constant supply), from the Llevels set (each community's L is stored in L_collect_1 by process_div_sta.jl).
## Panel definitions in leakage_panels.jl.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "leakage_panels.jl"))
d = load_vars(check_file(summary_file("Llevels")), :all_ii_collect_1, :all_ij_collect_1, :dℵij_collect_1, :L_collect_1)
bad = mask_bad_α!(d.all_ii_collect_1, d.all_ij_collect_1, d.dℵij_collect_1)   # drop communities with |α| > α_MAX (common.jl)
add_unsettled!("Llevels", bad, d.all_ii_collect_1, d.all_ij_collect_1, d.dℵij_collect_1)   # and those that never reached equilibrium
Ls = sort(unique(filter(isfinite, d.L_collect_1)))
cs_L = cgrad(:roma, length(Ls), categorical = true, rev = true)
f = Figure(fontsize = 35, size = (2000, 1600));
axs = leak_axes(f)
for (k, Lv) in enumerate(Ls)
    rows_L = findall(==(Lv), d.L_collect_1)   # communities with this leakage level (same order as in the pooled vectors)
    cv = leak_curves(d.all_ii_collect_1, d.all_ij_collect_1, d.dℵij_collect_1, rows_L)
    leak_lines!(axs, cv, cs_L[k])
    println("L = $(Lv): % αij > 0 at 0/15/30 °C ", round.(cv.pos[1][[1, 16, 31]], digits = 2),
            "; αij/αii min at $(Temp_rich[argmin(cv.ratio[1])]) °C")
end
Colorbar(f[1:2, 3], colormap = cs_L, limits = (minimum(Ls) - 0.05, maximum(Ls) + 0.05), ticks = Ls, label = "Leakage")
f
save_fig("alpha_leakage_levels", f)
