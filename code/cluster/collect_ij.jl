using JLD2, CSV, DataFrames
results_dir(name) = "../results/20261116/$(name)/"   # as in run_sets.jl (not included here, so the model code is not loaded)
## combines the 990 outputs of fit_ij.jl into ../results/20261116/<set>/αij_fitted.csv and lists missing tasks.
##   julia collect_ij.jl main      (or as a job: sbatch collect_ij.sh main)
set_name = ARGS[1]
in_dir = joinpath(results_dir(set_name), "inter_ij")
fitted_all = zeros(Float64, 9900, 6)
missing_idx = Int[]
for index in 1:990
    f = joinpath(in_dir, "fit_allij_$(index).jld2")
    if !isfile(f)
        push!(missing_idx, index); fitted_all[10*(index-1)+1:10*index, :] .= [0.0 0.0 0.0 0.0 Inf 0.0]; continue
    end
    @load f fitted
    fitted_all[10*(index-1)+1:10*index, :] = fitted
end
out = joinpath(results_dir(set_name), "αij_fitted.csv")
CSV.write(out, DataFrame(fitted_all, ["B0","E","Th","Ed","AIC","r2"]), writeheader=false)
println(isempty(missing_idx) ? "all 990 tasks present" : "MISSING tasks (rerun with sbatch --array=<list> fit_ij.sh $(set_name)): " * join(missing_idx, ","))
println("saved ", out)
