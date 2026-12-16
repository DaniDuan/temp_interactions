include("./fitting.jl");
include("./run_sets.jl");
## αij TPC fits for the single example community of a run set (after single_com.jl): 10 αij per array task,
## 990 tasks = 9900 pairs; combine with collect_ij.jl.   sbatch fit_ij.sh main
set_name = ARGS[1]
num_temps = 38
Tr=273.15+10; Ed=3.5
index = parse(Int, ENV["SLURM_ARRAY_TASK_ID"])

@load joinpath(data_dir(set_name), "1com0.jld2") all_ℵij
out_dir = joinpath(results_dir(set_name), "inter_ij"); mkpath(out_dir)

fitted = zeros(Float64, 10, 6)
for n in 1:10
    i = 10*(index-1) + n
    αij = [all_ℵij[t][i] for t in 1:num_temps]
    Nα, init_in, AIC_in, temp_all, allα = try_params(αij, num_temps, 2000)
    try
        fit = fit_SS(temp_all, allα, init_in)   # bounded, see fitting.jl
        params = from_fit(fit.param)   # stored as [B0, E, Tpk, Ed]
        ss_res = sum((allα .- temp_SS(temp_all, params)).^2)
        fitted[n, :] = vcat(params, Nα * log(ss_res / Nα) + 2 * 4, calculate_r2(fit, temp_all, allα))
    catch e
        fitted[n, :] = [0.0, 0.0, 0.0, 0.0, Inf, 0.0]
    end
end
@save joinpath(out_dir, "fit_allij_$(index).jld2") fitted
