## Trade-off between ln(B0) and E in the Lax et al. 2020 species: Boltzmann–Arrhenius fit (Tr = 10 °C, as in our model) to each species' mean
## monoculture growth rate at temperatures ≤ 25 °C, ordinary (unweighted) least squares on the mean rates (WEIGHTED=1: weights 1/SE² of the
## log rates). Prints the correlation, the same with the fitting-error
## covariance removed, a null with independent B0 and E, and the temperature of minimum variation of growth rates, x = -ρσ_B/σ_E.
## Gives the trade-off of the run set rhoLax87 (cluster/run_sets.jl; SI figure on the trade-off). Data: Lax et al. (2020), FigShare doi:10.6084/m9.figshare.8285543.
## Nothing saved. usage (from code/): julia analysis/lax_trade_off.jl ../data/lax2020/1-GrowthRates_Data.txt
using DelimitedFiles, Statistics, LinearAlgebra, Random
D, h = readdlm(ARGS[1], '\t', header = true)
k = 8.617e-5; Tr = 283.15
sp = unique(D[:, 1]); lnB = Float64[]; E = Float64[]; Cs = Matrix{Float64}[]
for s in sp
    I = [i for i in axes(D, 1) if D[i, 1] == s && D[i, 2] <= 25]
    T = Float64.(D[I, 2]) .+ 273.15; r = Float64.(D[I, 4]); se = Float64.(D[I, 6]) ./ r
    x = (1 / Tr .- 1 ./ T) ./ k; X = [ones(length(x)) x]
    W = get(ENV, "WEIGHTED", "0") == "1" ? Diagonal(1 ./ se .^ 2) : Diagonal(fill(1 / mean(se .^ 2), length(se)))   # unweighted: equal weights (scaled so C is comparable)
    C = inv(X' * W * X); b = C * X' * W * log.(r); push!(lnB, b[1]); push!(E, b[2]); push!(Cs, C)
end
ρ = cor(lnB, E); St = cov(hcat(lnB, E)) - mean(Cs)
Random.seed!(1)
nul = [cor(mean(lnB) .+ sqrt(St[1, 1]) .* randn(length(sp)) .+ [(cholesky(Symmetric(C)).L * randn(2))[1] for C in Cs],
           sqrt(St[2, 2]) .* randn(length(sp)) .+ [(cholesky(Symmetric(C)).L * randn(2))[2] for C in Cs]) for _ in 1:5000]
xs = -ρ * std(lnB) / std(E)
println("ρ = ", round(ρ, digits = 2), "; without fitting error ", round(St[1, 2] / sqrt(St[1, 1] * St[2, 2]), digits = 2),
        "; P(null ≤ observed) = ", round(mean(nul .<= ρ), digits = 3), "; sd ln B0 ", round(std(lnB), digits = 2), ", sd E ", round(std(E), digits = 2),
        "; minimum variation of growth rates at ", round(1 / (1 / Tr - k * xs) - 273.15, digits = 1), " °C")
