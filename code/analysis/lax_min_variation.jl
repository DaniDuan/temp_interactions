## Temperature of minimum variation of growth rate among the Lax et al. 2020 strains, read directly from fitted TPCs: each strain's fitted curve is
## evaluated on a 0.1 °C grid and the variance across strains of ln(growth rate) is minimised over temperature.
##   (1) their Ratkowsky fits, sqrt(r) = b (T - T0) (2-GrowthRates_Model.txt; they fitted 8-25 °C), on 8-25 °C;
##   (2) our Boltzmann–Arrhenius fits (unweighted, rates up to 25 °C, Tr = 10 °C, as lax_trade_off.jl), on 0-30 °C.
## (2) is the open diamond of the SI figure on the trade-off (also computed in analysis/figures/fig_SI_rho_sensitivity.jl). Data: Lax et al. (2020),
## FigShare doi:10.6084/m9.figshare.8285543. Nothing saved. usage (from code/): julia analysis/lax_min_variation.jl ../data/lax2020/
using DelimitedFiles, Statistics, Printf
dir = ARGS[1]; k = 8.617e-5; Tr = 283.15; Tg = collect(0.0:0.1:30.0)
M, _ = readdlm(joinpath(dir, "2-GrowthRates_Model.txt"), '\t', header = true)
b = Float64.(M[:, 2]); T0 = Float64.(M[:, 4])
g8 = Tg[Tg .>= 8 .&& Tg .<= 25]
v1 = [var(log.((b .* (T .- T0)) .^ 2)) for T in g8]
@printf("(1) their Ratkowsky fits (%d strains): minimum variation of ln growth rate at %.1f °C (8-25 °C)\n", length(b), g8[argmin(v1)])
D, _ = readdlm(joinpath(dir, "1-GrowthRates_Data.txt"), '\t', header = true)
lB = Float64[]; E = Float64[]
for s in unique(D[:, 1])
    I = [i for i in axes(D, 1) if D[i, 1] == s && D[i, 2] <= 25]
    TK = Float64.(D[I, 2]) .+ 273.15; x = (1 / Tr .- 1 ./ TK) ./ k
    c = [ones(length(x)) x] \ log.(Float64.(D[I, 4])); push!(lB, c[1]); push!(E, c[2])
end
v2 = [var(lB .+ E .* ((1 / Tr - 1 / (T + 273.15)) / k)) for T in Tg]
@printf("(2) our Boltzmann fits (%d strains): minimum variation of ln growth rate at %.1f °C (0-30 °C)\n", length(lB), Tg[argmin(v2)])
