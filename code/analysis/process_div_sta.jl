include(isfile(joinpath(@__DIR__, "sim_frame.jl")) ? joinpath(@__DIR__, "sim_frame.jl") : joinpath(@__DIR__, "..", "sim_frame.jl"))   # next to it on Harvey, in code/ locally
using ProgressMeter, Glob#, ColorSchemes, RCall
num_temps = 31
N=100; M=50
Temp_rich = range(0, num_temps-1, length = num_temps)

############## collecting results ##############
## modular communities (cluster/sim_set.jl); usage on the cluster: julia process_div_sta.jl ../data/<run date>/<set>/   (or: sbatch process_set.sh <set> [date])
data_dir = isempty(ARGS) ? "../data/20261104/p05_modular/" : ARGS[1]   # e.g. julia process_div_sta.jl ../data/20261107/main/
path_1 = glob("Eff_iters0_ρ1_*", data_dir)
## leakage level of each community (runs from cluster/sim_set.jl save L_value; NaN for older runs), same order as path_1
L_collect_1 = [jldopen(f -> haskey(f, "L_value") ? Float64(f["L_value"]) : NaN, pth) for pth in path_1]
progress = Progress(length(path_1)*num_temps; desc="Progress running:")

all_rich_collect_1 = Vector{Vector{Float64}}(); all_ii_collect_1 = Vector{Vector{Float64}}(); all_ij_collect_1 = Vector{Vector{Float64}}(); 
all_leading_collect_1 = Vector{Vector{ComplexF64}}(); dℵij_collect_1 = Vector{Vector{Float64}}(); dℵij_chesson_collect_1 = Vector{Vector{Float64}}(); all_sur_collect_1 = Vector{Vector{Vector{Int}}}();
## survivors only (the species in the community Jacobian J = diag(C*) ℵ), one value per community:
##   dsur: mean αij/αii over surviving pairs; rowdom: Σj |αij/αii| per survivor (row-sum diagonal dominance, < 1 = dominant), averaged over survivors;
##   relres: relative resilience Re(λmax)/max_i J_ii (1 = interactions do not slow recovery below the weakest self-regulation)
dsur_collect_1 = Vector{Vector{Float64}}(); rowdom_collect_1 = Vector{Vector{Float64}}(); relres_collect_1 = Vector{Vector{Float64}}();
## diversity of survivors, one value per community: Shannon H = -Σ p ln p and Simpson (inverse) 1/Σ p², p = relative biomass (all_C)
shannon_collect_1 = Vector{Vector{Float64}}(); simpson_collect_1 = Vector{Vector{Float64}}();
## variance of the effective growth rates r across all N species, one value per community (for f0 in analysis/figures/fig_main_richness.jl)
var_r_collect_1 = Vector{Vector{Float64}}();
## mean equilibrium resource and consumer abundance, one value per community
meanR_collect_1 = Vector{Vector{Float64}}(); meanC_collect_1 = Vector{Vector{Float64}}();
## per-community α summaries over all N species (so comparisons across run sets can use the small file): mean αii, mean αj≠i,
## mean αj≠i/αii (|ratio| ≤ 100, as in the figures) and Var(log|αj≠i|)
mii_collect_1 = Vector{Vector{Float64}}(); mij_collect_1 = Vector{Vector{Float64}}(); mratio_collect_1 = Vector{Vector{Float64}}(); varlogij_collect_1 = Vector{Vector{Float64}}();
## largest |α| of each community (all N² entries), so plots can drop numerically broken matrices (α_MAX in analysis/figures/common.jl)
maxabsα_collect_1 = Vector{Vector{Float64}}();
## Chesson's relative limitation ratio (αij/ri)/(αjj/rj) averaged over pairs of surviving species (|ratio| ≤ 100), one value per community,
## as in analysis/figures/fig_main_richness.jl (com_mean_se with sur), so plots need not load the pooled dℵij_chesson_collect_1
chesson_sur_collect_1 = Vector{Vector{Float64}}();
## survivor indices as Int; a temperature that failed in the simulation stores [NaN], read as no survivors
sur_int(x) = (x isa AbstractVector && all(isfinite, x)) ? Int.(x) : Int[]
idx = collect(CartesianIndices(zeros(Float64, N, N)))
ind_off = [idx[i,j] for i in 1:N for j in 1:N if i != j]
@time for j in 1: num_temps
    richness_H = Float64[]; all_ii_H = Float64[]; all_ij_H = Float64[]; 
    leading = ComplexF64[]; dℵij_H = Float64[]; dℵij_chesson_H = Float64[]; sur_H = Vector{Vector{Int}}()
    dsur_H = Float64[]; rowdom_H = Float64[]; relres_H = Float64[]; shannon_H = Float64[]; simpson_H = Float64[]; var_r_H = Float64[]; meanR_H = Float64[]; meanC_H = Float64[]
    mii_H = Float64[]; mij_H = Float64[]; mratio_H = Float64[]; varlogij_H = Float64[]; maxabsα_H = Float64[]; chesson_sur_H = Float64[]
    for i in 1:length(path_1)
        @load path_1[i] rich all_leading all_ℵii all_ℵij all_r all_sur all_C all_R
        A = fill(NaN, N, N); r = fill(NaN, N)
        if length(all_ℵij[j]) == N*(N-1)   # a temperature that failed in the simulation stores [NaN]
            A[ind_off] = all_ℵij[j]
            A[diagind(A)] = all_ℵii[j]
            r = all_r[j]
        end
        push!(meanR_H, mean(all_R[j])); push!(meanC_H, mean(all_C[j]))   # mean R* over resources, mean C* over survivors (SI equilibrium abundances)
        push!(var_r_H, length(r) == N ? var(r) : NaN)   # failed runs store [NaN]
        dℵij = [A[j, i]/A[j, j] for i in 1:N for j in 1:N if j != i]
        dℵij_chesson = [(A[i, j]/r[i])/(A[j, j]/r[j]) for i in 1:N for j in 1:N if j != i]
        ratio_ok = filter(x -> isfinite(x) && -100 <= x <= 100, dℵij)
        push!(mii_H, mean(diag(A))); push!(mij_H, mean(A[ind_off])); push!(mratio_H, isempty(ratio_ok) ? NaN : mean(ratio_ok))
        push!(varlogij_H, var(log.(abs.(A[ind_off]))))   # NaN for failed runs
        push!(maxabsα_H, (v = filter(!isnan, A); isempty(v) ? NaN : maximum(abs, v)))   # Inf counts as too large
        append!(richness_H, rich[j]); append!(all_ii_H, diag(A)); append!(all_ij_H, A[ind_off]); 
        append!(leading, all_leading[j]); append!(dℵij_H, dℵij); append!(dℵij_chesson_H, dℵij_chesson); push!(sur_H, sur_int(all_sur[j])); 
        sv = sur_int(all_sur[j])   # survivors, in the same order as all_C[j]
        Cs = all_C[j] isa AbstractVector ? filter(isfinite, all_C[j]) : Float64[]
        pv = Cs ./ sum(Cs)
        push!(shannon_H, isempty(Cs) ? NaN : -sum(pv .* log.(pv))); push!(simpson_H, isempty(Cs) ? NaN : 1 / sum(pv .^ 2))
        if length(sv) >= 2
            push!(dsur_H, mean([A[a, b]/A[a, a] for a in sv for b in sv if b != a]))
            push!(rowdom_H, mean([sum(abs(A[a, b]/A[a, a]) for b in sv if b != a) for a in sv]))
            push!(relres_H, real(all_leading[j]) / maximum(all_C[j] .* [A[a, a] for a in sv]))
            q = filter(y -> isfinite(y) && -100 <= y <= 100, [(A[a, b]/r[a])/(A[b, b]/r[b]) for a in sv for b in sv if b != a])
            push!(chesson_sur_H, isempty(q) ? NaN : mean(q))
        else
            push!(dsur_H, NaN); push!(rowdom_H, NaN); push!(relres_H, NaN); push!(chesson_sur_H, NaN)
        end
        next!(progress)
    end 
    push!(all_rich_collect_1, richness_H); push!(all_ii_collect_1, all_ii_H); push!(all_ij_collect_1, all_ij_H); 
    push!(all_leading_collect_1, leading); push!(dℵij_collect_1, dℵij_H); push!(dℵij_chesson_collect_1, dℵij_chesson_H); push!(all_sur_collect_1, sur_H); 
    push!(dsur_collect_1, dsur_H); push!(rowdom_collect_1, rowdom_H); push!(relres_collect_1, relres_H)
    push!(shannon_collect_1, shannon_H); push!(simpson_collect_1, simpson_H); push!(var_r_collect_1, var_r_H); push!(meanR_collect_1, meanR_H); push!(meanC_collect_1, meanC_H)
    push!(mii_collect_1, mii_H); push!(mij_collect_1, mij_H); push!(mratio_collect_1, mratio_H); push!(varlogij_collect_1, varlogij_H); push!(maxabsα_collect_1, maxabsα_H); push!(chesson_sur_collect_1, chesson_sur_H)
end 

sta_1 = [sum(real.(all_leading_collect_1[t]) .< 0)/length(all_leading_collect_1[t]) for t in 1:num_temps]

@save joinpath(data_dir, "summary_stability_rho_chesson.jld2") all_rich_collect_1 all_ii_collect_1 all_ij_collect_1 all_leading_collect_1 dℵij_collect_1 dℵij_chesson_collect_1 all_sur_collect_1 dsur_collect_1 rowdom_collect_1 relres_collect_1 shannon_collect_1 simpson_collect_1 var_r_collect_1 L_collect_1 meanR_collect_1 meanC_collect_1

## small file for plotting (analysis/figures/): richness, stability and the survivor-based measures, one value per community
@save joinpath(data_dir, "summary_stability_survivors.jld2") all_rich_collect_1 all_leading_collect_1 dsur_collect_1 rowdom_collect_1 relres_collect_1 shannon_collect_1 simpson_collect_1 var_r_collect_1 L_collect_1 meanR_collect_1 meanC_collect_1 mii_collect_1 mij_collect_1 mratio_collect_1 varlogij_collect_1 maxabsα_collect_1 chesson_sur_collect_1

## survivor-based diagonal dominance and relative resilience (mean per temperature), and their relation to richness
rich_mean = [mean(all_rich_collect_1[t]) for t in 1:num_temps]
for (lab, x) in [("mean αij/αii (survivors)", dsur_collect_1), ("Σj |αij/αii| (survivors)", rowdom_collect_1), ("relative resilience", relres_collect_1),
                 ("Shannon H", shannon_collect_1), ("Simpson 1/Σp²", simpson_collect_1)]
    println(rpad(lab, 26), round.([mean(filter(isfinite, x[t])) for t in 1:num_temps][1:5:31], sigdigits = 3), "  (0, 5, ..., 30 °C)")
end
println("richness                  ", round.(rich_mean[1:5:31], digits = 2))
