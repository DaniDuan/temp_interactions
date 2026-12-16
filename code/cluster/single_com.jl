include("./fitting.jl");
include("./run_sets.jl");
## Single example community (seed 6) over 0-37 °C for the run set given as the first argument, for the TPC figures
## (Fig. 2-type panels, SI TPC and example-community figures): simulates, then fits Sharpe-Schoolfield TPCs to
## αii (100) and to Σ_j αij per species (100). The 9900 αij fits run as an array afterwards (fit_ij.jl, collect_ij.jl).
##   sbatch single_com.sh main
set_name = ARGS[1]
s = get_set(set_name)
s.L === :levels && error("single_com.jl is not set up for the leakage-level set")

N=100
M=50
## per-species leakage L_i ~ Normal(s.L, L_SD), drawn right after the seed inside the loop, so identical at every temperature
num_temps = 38
Temp_rich = range(0, num_temps-1, length = num_temps)
temp = collect(Temp_rich .+273.15)
ρ_t = [s.ρ_t s.ρ_t]
niche = fill(1.0, M, N)
Tr=273.15+10; Ed=3.5

tspan = (0.0, 2.5e10)
x0 = vcat(fill(0.1, N), fill(1, M))
condition(du, t, integrator) = norm(integrator(t, Val{1})) <= eps() # all consumers and resources at steady state
affect!(integrator) = terminate!(integrator)
cb = DiscreteCallback(condition, affect!)

all_ℵii = Vector{Vector{Float64}}(); all_ℵij = Vector{Vector{Float64}}(); all_ℵij_sum = Vector{Vector{Float64}}()
all_r = Vector{Vector{Float64}}(); all_C = Vector{Vector{Float64}}(); all_R = Vector{Vector{Float64}}(); rich = Float64[]
for i in range(0, stop = num_temps-1, length = num_temps)
    T = 273.15 + i
    Random.seed!(6)   # same community at every temperature: traits are redrawn identically, only T changes
    L = draw_L(s.L, N)   # same per-species leakage at every temperature (drawn after the seed; as in example_params, figs common.jl)
    p = generate_params(N, M; f_u=F_u, f_m=F_m, f_ρ=F_ρ, f_ω=F_ω, L=L, T=T, ρ_t=ρ_t, Tr=Tr, Ed=Ed, niche = niche, input_type = s.input, s.struct_kw...)
    prob = ODEProblem(dxx!, x0, tspan, p)
    sol =solve(prob, AutoVern7(Rodas5()), save_everystep = false, callback=cb)
    ℵ = Eff_LV_params(p=p, sol=sol).ℵ
    push!(all_ℵii, diag(ℵ)); push!(all_ℵij, [ℵ[i,j] for i in 1:N for j in 1:N if i != j])
    push!(all_ℵij_sum, [sum(ℵ[i,j] for j in 1:N if j != i) for i in 1:N])   # effect of all other species on i
    C = sol.u[end][1:N]; push!(all_C, C); push!(all_R, sol.u[end][N+1:N+M]); push!(rich, sum(C .> 1.0e-7))
    push!(all_r, Eff_LV_params(p=p, sol=sol).r)
    println("$(set_name): T = $(i) °C done, richness $(rich[end])"); flush(stdout)
end
out_data = data_dir(set_name); out_fit = results_dir(set_name); mkpath(out_data); mkpath(out_fit)
@save joinpath(out_data, "1com0.jld2") all_ℵii all_ℵij all_ℵij_sum all_r all_C all_R rich

########### TPC fits ###########
function fit_one(α)
    Nα, init_in, AIC_in, temp_all, allα = try_params(α, num_temps, 2000)
    try
        fit = fit_SS(temp_all, allα, init_in)   # bounded, see fitting.jl
        params = from_fit(fit.param)   # stored as [B0, E, Tpk, Ed]
        ss_res = sum((allα .- temp_SS(temp_all, params)).^2)
        return vcat(params, Nα * log(ss_res / Nα) + 2 * 4, calculate_r2(fit, temp_all, allα))
    catch e
        return [0.0, 0.0, 0.0, 0.0, Inf, 0.0]
    end
end
df_names = ["B0","E","Th","Ed","AIC","r2"]
for (lab, x) in [("αii", all_ℵii), ("αij_sum", all_ℵij_sum)]
    fitted = zeros(Float64, N, 6)
    Threads.@threads for i in 1:N
        fitted[i, :] = fit_one([x[t][i] for t in 1:num_temps])
    end
    CSV.write(joinpath(out_fit, "$(lab)_fitted.csv"), DataFrame(fitted, df_names), writeheader=false)
    println("$(set_name): $(lab) fits saved"); flush(stdout)
end
