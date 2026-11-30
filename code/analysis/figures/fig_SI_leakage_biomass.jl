## SI leakage levels: total consumer biomass and total resource abundance at equilibrium across temperature, for L = 0.1, ..., 0.7
## (ρ = -0.5, constant supply; Llevels set, 142 communities per leakage level). Mean ± SE across communities.
## Total biomass = mean C* of survivors × richness; total resource = mean R* × M. Communities in which a resource never reaches steady
## state (mean R* > R_MAX, see fig_SI_abundance.jl) are left out.
include(joinpath(@__DIR__, "common.jl"))
d = load_vars(check_file(survivors_file("Llevels")), :meanR_collect_1, :meanC_collect_1, :all_rich_collect_1, :L_collect_1)
Ls = sort(unique(filter(isfinite, d.L_collect_1)))
cs_L = cgrad(:roma, length(Ls), categorical = true, rev = true)
totC = [d.meanC_collect_1[t] .* d.all_rich_collect_1[t] for t in 1:num_temps]
totR = [d.meanR_collect_1[t] .* M for t in 1:num_temps]
ok = [.!(d.meanR_collect_1[t] .> R_MAX) for t in 1:num_temps]
n_un = sum(sum(.!o) for o in ok); n_un > 0 && println("left out $(n_un) community × temperature case(s) with mean R* > $(R_MAX)")

f = Figure(fontsize = 32, size = (2000, 800));
for (c, (x, lab)) in enumerate([(totC, "Total consumer biomass"), (totR, "Total resource abundance")])
    ax = Axis(f[1, c], xlabel = "Temperature (°C)", ylabel = lab, ylabelsize = 38, xgridvisible = false, ygridvisible = false)
    for (k, Lv) in enumerate(Ls)
        rows_L = d.L_collect_1 .== Lv
        y = [mean_se(x[t][rows_L .& ok[t]]) for t in 1:num_temps]; m, e = first.(y), last.(y)
        band!(ax, Temp_rich, m .- e, m .+ e, color = (cs_L[k], 0.25)); lines!(ax, Temp_rich, m, color = cs_L[k], linewidth = 3)
        c == 1 && println("L = $(Lv): total biomass at 0/15/30 °C ", round.(m[[1, 16, 31]], digits = 1))
        c == 2 && println("L = $(Lv): total resource at 0/15/30 °C ", round.(m[[1, 16, 31]], digits = 2))
    end
    Label(f[1, c, TopLeft()], "($('a' + c - 1))")
end
Colorbar(f[1, 3], colormap = cs_L, limits = (minimum(Ls) - 0.05, maximum(Ls) + 0.05), ticks = Ls, label = "Leakage")
f
save_fig("biomass_resource_leakage_levels", f)
