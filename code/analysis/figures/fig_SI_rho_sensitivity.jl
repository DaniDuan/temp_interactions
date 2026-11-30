include(joinpath(@__DIR__, "common.jl")); using Printf, DelimitedFiles

## SI (trait sensitivity): the trade-off between ln(B0) and E, ρ = 0, -0.5 (main) and ≈ -1 (run sets rho0, main, rho1, 999 communities each).
## (a) mean αii, (b) mean αj≠i, (c) mean αj≠i/αii, per community then mean ± SE across communities (as fig_SI_um_means.jl);
## (d) richness relative to its maximum (mean ± SE), with Lax et al. (2020)'s fraction of pairs coexisting (right axis, own scale) and an inset:
##     temperature of maximum richness against ρ (points: our runs, purple: run set rhoLax87, ρ = -0.87 as estimated for the Lax et al. strains),
##     band: temperatures of minimum variation of uptake and respiration rates among our species, x = -ρ σ_lnB0/σ_E with x = (1/Tr - 1/T)/k;
##     open diamond: minimum variation of ln growth rate among the Lax et al. strains' fitted curves (analysis/lax_min_variation.jl);
##     filled diamond: their temperature with the highest fraction of pairs coexisting.
## Lax et al. data: FigShare doi:10.6084/m9.figshare.8285543, files 1-GrowthRates_Data.txt and 4-CocultureOutcomes.txt, saved in ../data/lax2020/
## (or set LAX_FILE to the path of 4-CocultureOutcomes.txt). Output: ../results/figures/trait_rho_sensitivity.pdf.
## usage (from code/): include("analysis/figures/fig_SI_rho_sensitivity.jl")
lax_file = get(ENV, "LAX_FILE", joinpath("..", "data", "lax2020", "4-CocultureOutcomes.txt"))

function rho_data(set)
    d = load_vars(check_file(survivors_file(set)), :all_rich_collect_1, :mii_collect_1, :mij_collect_1, :mratio_collect_1, :maxabsα_collect_1)
    bad = [d.maxabsα_collect_1[t] .> α_MAX for t in 1:num_temps]          # |α| > α_MAX (common.jl), as fig_SI_um_means.jl
    mask_per_com!(bad, d.mii_collect_1, d.mij_collect_1, d.mratio_collect_1)
    uns = unsettled_communities(set)                                        # never reached equilibrium (common.jl)
    mask_per_com!(uns, d.all_rich_collect_1, d.mii_collect_1, d.mij_collect_1, d.mratio_collect_1)
    return (rich = mean_se_T(d.all_rich_collect_1), mii = mean_se_T(d.mii_collect_1), mij = mean_se_T(d.mij_collect_1), ratio = mean_se_T(d.mratio_collect_1))
end
sets = [("rho0", 0.0, "ρ = 0", "#0758AE"), ("main", -0.5, "ρ = -0.5 (main)", :black), ("rho1", -0.9999, "ρ ≈ -1", "#FA8328")]
D = Dict(s => rho_data(s) for (s, _, _, _) in sets)
peak(s) = Temp_rich[argmax(replace(rho_data(s).rich[1], NaN => -Inf))]
pk = Dict(s => peak(s) for s in ("rho0", "main", "rhoLax87", "rho1"))

## Lax et al.: fraction of pairs coexisting (both species between 2% and 98%; bistable pairs excluded)
raw = readdlm(lax_file, '\t', String; skipstart = 1); laxT = [16.0, 25.0, 30.0]
dcoex = [mean([0.02 < parse(Float64, r[12]) < 0.98 for r in eachrow(raw) if parse(Float64, r[6]) == T && strip(r[16]) != "Yes"]) for T in laxT]
cdat = "#2E8B57"

f = Figure(fontsize = 24, size = (1500, 1150))
panels = [(:mii, L"\bar{α}_{ii}"), (:mij, L"\bar{α}_{j≠i}"), (:ratio, L"\overline{α_{j≠i}/α_{ii}}")]
for (k, (key, ylab)) in enumerate(panels)
    r, c = fldmod1(k, 2)
    ax = Axis(f[r, c], xlabel = "Temperature (°C)", ylabel = ylab, ygridvisible = false, xgridvisible = false)
    for (s, _, lab, col) in sets
        m, se = getproperty(D[s], key)
        band!(ax, Temp_rich, m .- se, m .+ se, color = (col, 0.2)); lines!(ax, Temp_rich, m, color = col, linewidth = 3.5, label = lab)
    end
    k == 1 && axislegend(ax, position = :lb, framevisible = false)
    Label(f[r, c, TopLeft()], "($('a' + k - 1))", font = :bold)
end

## (d) richness, Lax et al. coexistence, inset
axb = Axis(f[2, 2], xlabel = "Temperature (°C)", ylabel = "Richness (relative to maximum)", xgridvisible = false, ygridvisible = false)
axr = Axis(f[2, 2], ylabel = "Fraction of pairs coexisting (Lax et al.)", yaxisposition = :right, xgridvisible = false, ygridvisible = false)
hidexdecorations!(axr); hidespines!(axr); linkxaxes!(axb, axr)
for (s, _, lab, col) in sets
    m, se = D[s].rich; mx = maximum(filter(isfinite, m))
    band!(axb, Temp_rich, (m .- se) ./ mx, (m .+ se) ./ mx, color = (col, 0.2)); lines!(axb, Temp_rich, m ./ mx, color = col, linewidth = 3.5)
end
lines!(axr, laxT, dcoex, color = cdat, linewidth = 1.5, linestyle = :dot); scatter!(axr, laxT, dcoex, color = cdat, marker = :diamond, markersize = 20)
xlims!(axb, 0, 31); xlims!(axr, 0, 31); ylims!(axr, 0.25, 0.65)
Legend(f[2, 2, Top()], [MarkerElement(marker = :diamond, color = cdat, markersize = 16),
                        MarkerElement(marker = :diamond, color = :white, strokecolor = cdat, strokewidth = 2, markersize = 16)],
       ["Lax et al. (2020): pairs coexisting", "Lax et al.: minimum variation of growth rate"],
       orientation = :horizontal, framevisible = false, labelsize = 16, colgap = 10, patchsize = (14, 10), padding = (0, 0, 2, 0),
       tellwidth = false, valign = :bottom, halign = :right)
Label(f[2, 2, TopLeft()], "(d)", font = :bold)
kB = 8.62e-5; σB = Dict(:u => sqrt(0.137), :m => sqrt(0.255)); σE = Dict(:u => sqrt(0.14 * 0.81), :m => sqrt(0.14 * 0.57))
Tx(x) = 1 / (1 / Tr - kB * x) - 273.15; Tmin(ρ, tr) = Tx(-ρ * σB[tr] / σE[tr])
axp = Axis(f[2, 2], width = Relative(0.32), height = Relative(0.26), halign = 0.985, valign = 0.14, xreversed = true,
           xlabel = "ρ", ylabel = "Richness peak (°C)", xlabelsize = 16, ylabelsize = 16, xticklabelsize = 14, yticklabelsize = 14,
           xgridvisible = false, ygridvisible = false, backgroundcolor = :white, xticks = [0, -0.5, -1], yticks = [10, 20])
ρs = collect(range(-1, 0, length = 101)); band!(axp, ρs, Tmin.(ρs, :u), Tmin.(ρs, :m), color = (:black, 0.12))
for (s, ρ, _, col) in sets; scatter!(axp, [ρ], [pk[s]], color = col, markersize = 12); end
## Lax et al. strains: unweighted Boltzmann–Arrhenius fits to mean growth rates up to 25 °C (Tr as ours; as analysis/lax_trade_off.jl);
## ρ across strains, and the temperature of minimum variation from SI Eqn. eq:ratio_min_Appendix with their fitted σ_lnB0, σ_E and ρ
GR, _ = readdlm(joinpath(dirname(lax_file), "1-GrowthRates_Data.txt"), '\t', header = true)
lB = Float64[]; Ef = Float64[]
for sp in unique(GR[:, 1])
    I = [i for i in axes(GR, 1) if GR[i, 1] == sp && GR[i, 2] <= 25]
    xs = (1 / Tr .- 1 ./ (Float64.(GR[I, 2]) .+ 273.15)) ./ kB
    c = [ones(length(xs)) xs] \ log.(Float64.(GR[I, 4])); push!(lB, c[1]); push!(Ef, c[2])
end
lax_ρ = cor(lB, Ef)
lax_minvar = Tx(-lax_ρ * std(lB) / std(Ef))   # SI analytical minimum of trait variation (eq:ratio_min_Appendix) with their fitted traits: x* = -ρ σ_lnB0/σ_E
scatter!(axp, [lax_ρ], [lax_minvar], color = :white, strokecolor = cdat, strokewidth = 2, marker = :diamond, markersize = 14)
scatter!(axp, [lax_ρ], [25.0], color = cdat, marker = :diamond, markersize = 14)
scatter!(axp, [lax_ρ], [pk["rhoLax87"]], color = "#8C6BB1", markersize = 12)
text!(axp, -1.0, 12.5, text = @sprintf("Lax ρ ≈ %.2f", lax_ρ), align = (:right, :top), fontsize = 13, color = "#8C6BB1")
ylims!(axp, 5, 28); translate!(axp.blockscene, 0, 0, 10)
f
save_fig("trait_rho_sensitivity", f)

amax(v) = argmax(replace(v, NaN => -Inf)); amin(v) = argmin(replace(v, NaN => Inf))
for (s, ρ, _, _) in sets
    d = D[s]; @printf("%-5s ρ = %6.3f: richness peak %2.0f °C; min αj≠i/αii %2.0f °C; minimum variation u %.1f, m %.1f °C\n",
                      s, ρ, Temp_rich[amax(d.rich[1])], Temp_rich[amin(d.ratio[1])], Tmin(ρ, :u), Tmin(ρ, :m))
end
@printf("rhoLax87 richness peak %.0f °C; Lax et al. strains: minimum variation of growth rate %.1f °C\n", pk["rhoLax87"], lax_minvar)
