using JLD2, Glob, Statistics
include("./ratio_stats.jl") # ratio_stats(): inter-intraspecific and Chesson ratios, as in analysis/process_div_sta.jl

## Collects the Monod Ks test (cluster/sim_Harvey_eff_Ks.jl) into one file; means are calculated in analysis/figures/fig_SI_Monod.jl
## indices: [ρ][k] = input type ρ (1 constant, 2 leaching, 3 chemostat), Ks value k; r = replicate (rep_ids[ρ][k][r]); t = temperature
##   all_ii_collect[ρ][k][t][r] = αii of all N species (failed runs: [NaN])
##   αij (N(N-1) values per run, too large to keep) is stored as per-run statistics over its finite values, matrices [r, t]:
##   ij_n[ρ][k], ij_mean[ρ][k], ij_var[ρ][k], ij_min[ρ][k], ij_max[ρ][k]   (n = 0 for failed runs)
##   ij_neg[ρ][k] = number of negative αij, ij_med[ρ][k] = median αij
##   n, neg, med, mean and var ignore unrealistic values (|α| > α_cut); min and max are over all finite values so extremes can still be seen
##   rich_collect[ρ][k], leading_collect[ρ][k] = richness and leading eigenvalue (stability), matrices [r, t] (failed runs: NaN)
##   r_collect[ρ][k][t][r] = r of all N species, R_collect[ρ][k][t][r] = R* of all M resources, C_collect[ρ][k][t][r] = C* of survivors (failed runs: [NaN])
##   ratios (from the raw α, filtered at ±ratio_cut, see analysis/ratio_stats.jl), matrices [r, t]:
##   d_n[ρ][k], d_sum[ρ][k], d_sumsq[ρ][k] = count, sum and sum of squares of αj≠i/αii; ches[ρ][k] = community mean of (αij/ri)/(αjj/rj) over surviving pairs
path_Ks = "../data/20261116/Eff_Ks_modular/" # modular communities (structure = "modular"), from cluster/sim_Harvey_eff_Ks.jl
α_cut = 1
input_names = ["constant", "leaching", "chemostat"]
Ks_values = Any[0.1, 0.5, 1.0, 2.0, "linear"] # "linear" = linear-uptake baseline from the same script
num_temps = 31

############## collecting results ##############
rep_ids = [Vector{Vector{Int}}() for _ in input_names]
all_ii_collect = [Vector{Vector{Vector{Vector{Float64}}}}() for _ in input_names]
ij_n = [Vector{Matrix{Float64}}() for _ in input_names]; ij_mean = [Vector{Matrix{Float64}}() for _ in input_names]
ij_var = [Vector{Matrix{Float64}}() for _ in input_names]; ij_min = [Vector{Matrix{Float64}}() for _ in input_names]
ij_max = [Vector{Matrix{Float64}}() for _ in input_names]
ij_neg = [Vector{Matrix{Float64}}() for _ in input_names]; ij_med = [Vector{Matrix{Float64}}() for _ in input_names]
rich_collect = [Vector{Matrix{Float64}}() for _ in input_names]; leading_collect = [Vector{Matrix{ComplexF64}}() for _ in input_names]
r_collect = [Vector{Vector{Vector{Vector{Float64}}}}() for _ in input_names]
R_collect = [Vector{Vector{Vector{Vector{Float64}}}}() for _ in input_names]; C_collect = [Vector{Vector{Vector{Vector{Float64}}}}() for _ in input_names]
d_n = [Vector{Matrix{Float64}}() for _ in input_names]; d_sum = [Vector{Matrix{Float64}}() for _ in input_names]
d_sumsq = [Vector{Matrix{Float64}}() for _ in input_names]; ches = [Vector{Matrix{Float64}}() for _ in input_names]
@time for ρ in eachindex(input_names), Ks in Ks_values
    path = glob("Eff_iters0_ρ$(ρ)_Ks$(Ks)_rep*", path_Ks)
    reps = [parse(Int, match(r"_rep(\d+)\.jld2$", p)[1]) for p in path]
    path = path[sortperm(reps)]; sort!(reps)
    n_r = length(path)
    ii_k = [Vector{Vector{Float64}}() for _ in 1:num_temps]
    n_k = zeros(n_r, num_temps); mean_k = fill(NaN, n_r, num_temps); var_k = fill(NaN, n_r, num_temps)
    min_k = fill(NaN, n_r, num_temps); max_k = fill(NaN, n_r, num_temps)
    neg_k = zeros(n_r, num_temps); med_k = fill(NaN, n_r, num_temps)
    rich_k = fill(NaN, n_r, num_temps); leading_k = fill(NaN + 0im, n_r, num_temps)
    r_k = [Vector{Vector{Float64}}() for _ in 1:num_temps]; R_k = [Vector{Vector{Float64}}() for _ in 1:num_temps]; C_k = [Vector{Vector{Float64}}() for _ in 1:num_temps]
    dn_k = zeros(n_r, num_temps); dsum_k = zeros(n_r, num_temps); dsumsq_k = zeros(n_r, num_temps); ches_k = fill(NaN, n_r, num_temps)
    for r in 1:n_r
        @load path[r] all_ℵii all_ℵij rich all_sur all_r all_leading all_R all_C
        rich_k[r, :] = rich; leading_k[r, :] = all_leading
        for t in 1:num_temps
            push!(ii_k[t], all_ℵii[t]); push!(r_k[t], all_r[t]); push!(R_k[t], all_R[t]); push!(C_k[t], all_C[t])
            rs = ratio_stats(all_ℵii[t], all_ℵij[t], all_r[t]; sur = all_sur[t])   # Chesson ratio over surviving pairs only
            dn_k[r, t] = rs.d_n; dsum_k[r, t] = rs.d_sum; dsumsq_k[r, t] = rs.d_sumsq; ches_k[r, t] = rs.ches
            ij_all = filter(isfinite, all_ℵij[t])
            isempty(ij_all) && continue
            min_k[r, t] = minimum(ij_all); max_k[r, t] = maximum(ij_all)
            ij = filter(x -> abs(x) <= α_cut, ij_all)
            n_k[r, t] = length(ij)
            isempty(ij) && continue
            mean_k[r, t] = mean(ij); var_k[r, t] = length(ij) > 1 ? var(ij) : 0.0
            neg_k[r, t] = sum(ij .< 0); med_k[r, t] = median(ij)
        end
    end
    push!(rep_ids[ρ], reps); push!(all_ii_collect[ρ], ii_k)
    push!(ij_n[ρ], n_k); push!(ij_mean[ρ], mean_k); push!(ij_var[ρ], var_k); push!(ij_min[ρ], min_k); push!(ij_max[ρ], max_k)
    push!(ij_neg[ρ], neg_k); push!(ij_med[ρ], med_k)
    push!(rich_collect[ρ], rich_k); push!(leading_collect[ρ], leading_k)
    push!(r_collect[ρ], r_k); push!(R_collect[ρ], R_k); push!(C_collect[ρ], C_k)
    push!(d_n[ρ], dn_k); push!(d_sum[ρ], dsum_k); push!(d_sumsq[ρ], dsumsq_k); push!(ches[ρ], ches_k)
    println("$(input_names[ρ]), Ks = $(Ks): $(n_r) replicates, failed runs: $(sum(n_k .== 0))")
end

ches_survivors = true   # marks that ches is over surviving pairs (fig_SI_Monod.jl checks this)
@save joinpath(path_Ks, "summary_test_Ks.jld2") input_names Ks_values rep_ids all_ii_collect ij_n ij_mean ij_var ij_min ij_max ij_neg ij_med rich_collect leading_collect r_collect R_collect C_collect d_n d_sum d_sumsq ches ches_survivors
