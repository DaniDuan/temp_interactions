## SI community diversity across temperature (SI:sta_pro_Appendix), one run set (SET, default main):
##   (a) richness (left axis), Shannon diversity -Σ p ln p and Simpson diversity 1 - Σp² (two right-hand axes), as in diversity_<SET>.pdf
##   (b) Pielou's evenness, Shannon diversity / ln(richness)
## p = relative biomass of the survivors (process_div_sta.jl stores Shannon and 1/Σp²). Mean ± SE across communities; same communities
## as the richness in the main text (stable, |α| ≤ α_MAX, settled); communities with fewer than 2 survivors are left out of (b).
include(joinpath(@__DIR__, "common.jl"))
d = load_vars(check_file(survivors_file(SET)), :all_rich_collect_1, :shannon_collect_1, :simpson_collect_1, :all_leading_collect_1,
              :meanR_collect_1, :maxabsα_collect_1)
keep(t) = (real.(d.all_leading_collect_1[t]) .< 0) .& .!(d.meanR_collect_1[t] .> R_MAX) .& .!(d.maxabsα_collect_1[t] .> α_MAX)
S, H, invD = d.all_rich_collect_1, d.shannon_collect_1, d.simpson_collect_1
curve(f; minS = 1) = mean_se_T([(k = keep(t) .& (S[t] .>= minS); f(t)[k]) for t in 1:num_temps])
rich = curve(t -> S[t]); shan = curve(t -> H[t]); simp = curve(t -> 1 .- 1 ./ invD[t]); piel = curve(t -> H[t] ./ log.(S[t]); minS = 2)
for (lab, (m, _)) in [("richness", rich), ("Shannon", shan), ("Simpson", simp), ("Pielou", piel)]
    println(rpad(lab, 10), "max at $(Temp_rich[argmax(m)]) °C ($(round(maximum(m), digits = 2))); 0 °C $(round(m[1], digits = 2)), 30 °C $(round(m[end], digits = 2))")
end

padlims(y, e) = (hi = maximum(y .+ e); lo = minimum(y .- e); (lo - 0.05*(hi - lo), hi + 0.3*(hi - lo)))
## extra y axis on the right of grid g (column col_k), sharing x with ax_main (as overlay_axis! in fig_main_richness.jl)
function extra_axis!(g, ax_main, col_k, lims, ylab, col)
    ax_d = Axis(g[1, 1], ygridvisible = false, xgridvisible = false); hidedecorations!(ax_d); hidespines!(ax_d)
    linkxaxes!(ax_main, ax_d); ylims!(ax_d, lims)
    ax_y = Axis(g[1, col_k], width = 0, yaxisposition = :right, ylabel = ylab, ylabelsize = 40,
                ygridvisible = false, xgridvisible = false)
    hidexdecorations!(ax_y); hidespines!(ax_y, :t, :b, :l); ylims!(ax_y, lims)
    return ax_d
end
line_band!(ax, (m, e), col) = (band!(ax, Temp_rich, m .- e, m .+ e, color = (col, 0.3)); lines!(ax, Temp_rich, m, color = (col, 0.9), linewidth = 5))

f = Figure(fontsize = 35, size = (2600, 900));
ga = f[1, 1] = GridLayout()
cols = ("#015845", "#376298", "#C25E8B")
ax = Axis(ga[1, 1], xlabel = "Temperature (°C)", ylabel = "Richness", xlabelsize = 45, ylabelsize = 45,
          xgridvisible = false, ygridvisible = false)
line_band!(ax, rich, cols[1]); ylims!(ax, padlims(rich...))
for (k, (y, col, lab)) in enumerate([(shan, cols[2], "Shannon diversity"), (simp, cols[3], "Simpson diversity")])
    line_band!(extra_axis!(ga, ax, k + 1, padlims(y...), lab, col), y, col)
end
colgap!(ga, 1, 10); colgap!(ga, 2, 25)
Legend(ga[1, 1], [LineElement(color = (c, 0.9), linewidth = 5) for c in cols], ["Richness", "Shannon diversity", "Simpson diversity"],
       tellheight = false, tellwidth = false, halign = :center, valign = :top, orientation = :horizontal, framevisible = false, labelsize = 30)
ax_b = Axis(f[1, 2], xlabel = "Temperature (°C)", ylabel = "Pielou's evenness", xlabelsize = 45, ylabelsize = 45, xgridvisible = false, ygridvisible = false)
line_band!(ax_b, piel, "#8273AC"); ylims!(ax_b, padlims(piel...))   # same padding as the axes in (a)
Label(f[1, 1, TopLeft()], "(a)"); Label(f[1, 2, TopLeft()], "(b)")
colsize!(f.layout, 1, Relative(0.6)); colgap!(f.layout, 80)
f
save_fig("diversity_evenness_$(SET)", f)
