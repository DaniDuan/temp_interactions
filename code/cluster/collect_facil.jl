using JLD2, Glob, Statistics
## Fraction of facilitative interactions (αij > 0, i ≠ j; competition is αij < 0, as αii < 0) among ordered pairs of surviving species,
## one value per community and temperature, for the few-resource supply test (SI, alpha_supply_levels panel d).
## Communities are read in the same glob order as process_div_sta.jl, so they line up with summary_stability_survivors.jld2.
##   julia collect_facil.jl <set> [date]      (or as a job: sbatch collect_facil.sh <set> [date])
## writes ../data/<date>/<set>/summary_facil.jld2 (facil_sur_collect_1: 31 vectors, one value per community; NaN if < 2 survivors)
set_name = ARGS[1]
d = length(ARGS) >= 2 ? ARGS[2] : "20261116"
data_dir = "../data/$(d)/$(set_name)/"
num_temps = 31; N = 100
path_1 = glob("Eff_iters0_ρ1_*", data_dir)
isempty(path_1) && error("no community files in $(data_dir)")
sur_int(x) = (x isa AbstractVector && all(isfinite, x)) ? Int.(x) : Int[]   # failed temperatures store [NaN]
pairs_ij = [(i, j) for i in 1:N for j in 1:N if i != j]                       # order of all_ℵij in sim_set.jl
facil_sur_collect_1 = [fill(NaN, length(path_1)) for _ in 1:num_temps]
for (c, pth) in enumerate(path_1)
    all_ℵij, all_sur = jldopen(f -> (f["all_ℵij"], f["all_sur"]), pth)
    for t in 1:num_temps
        sv = sur_int(all_sur[t]); v = all_ℵij[t]
        (length(sv) < 2 || length(v) != N * (N - 1)) && continue
        alive = falses(N); alive[sv] .= true
        a = [v[k] for (k, (i, j)) in enumerate(pairs_ij) if alive[i] && alive[j] && isfinite(v[k])]
        isempty(a) || (facil_sur_collect_1[t][c] = mean(a .> 0))
    end
end
out = joinpath(data_dir, "summary_facil.jld2")
@save out facil_sur_collect_1
println("communities: ", length(path_1), "; mean fraction facilitative at 0/15/30 °C: ",
        [round(mean(filter(isfinite, facil_sur_collect_1[t])), digits = 3) for t in (1, 16, 31)])
println("saved ", out)
