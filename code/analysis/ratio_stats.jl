## Per-community summaries of the two ratios in analysis/figures/fig_main_richness.jl, with the same definitions and filter as analysis/process_div_sta.jl:
##   inter-intraspecific ratio  αj≠i/αii       = A[j, i]/A[j, j]
##   Chesson's limitation ratio (αij/ri)/(αjj/rj) = (A[i, j]/r[i])/(A[j, j]/r[j])
## over all ordered pairs (i ≠ j) of all N species (αj≠i/αii) or of surviving species only (Chesson, when sur is given),
## keeping finite values within ±ratio_cut.
## Returns the count, sum and sum of squares of the kept αj≠i/αii values (pooled mean and SE across communities can be rebuilt from these),
## and the community mean of Chesson's ratio (averaged again across communities, as in fig_main_richness.jl).
using LinearAlgebra, Statistics
ratio_cut = 100
function ratio_stats(ℵii, ℵij, r; sur = nothing)   # sur: indices of surviving species (Chesson over survivor pairs)
    N = length(ℵii)
    (N < 2 || !all(isfinite, r)) && return (d_n = 0.0, d_sum = 0.0, d_sumsq = 0.0, ches = NaN) # failed run
    A = zeros(N, N)
    A[[CartesianIndex(i, j) for i in 1:N for j in 1:N if i != j]] = ℵij # same order as all_ℵij in the simulations
    A[diagind(A)] = ℵii
    keep(v) = filter(x -> isfinite(x) && -ratio_cut <= x <= ratio_cut, v)
    d = keep([A[j, i]/A[j, j] for i in 1:N for j in 1:N if j != i])
    alive = sur === nothing ? trues(N) : (a = falses(N); a[sur] .= true; a)
    c = keep([(A[i, j]/r[i])/(A[j, j]/r[j]) for i in 1:N for j in 1:N if j != i && alive[i] && alive[j]])
    return (d_n = Float64(length(d)), d_sum = sum(d; init = 0.0), d_sumsq = sum(abs2, d; init = 0.0), ches = isempty(c) ? NaN : mean(c))
end
