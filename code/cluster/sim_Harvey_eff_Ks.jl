include("./sim_frame.jl");

## Supplementary test: Monod uptake (u as umax, uptake = u * R/(Ks + R))
## saves α, richness, r, stability (leading eigenvalue), R* and C*, as in cluster/sim_set.jl
## Each array task runs one replicate community for one Ks across all 31 temperatures, for each input type.
## No seed is set, so every task draws independent communities.

N=100
M=50
## per-species leakage L_i ~ Normal(0.3, 0.04), truncated to [0, 1], drawn with each new community (as draw_L in run_sets.jl)
draw_L(L_mean, N) = L_mean == 0 ? zeros(N) : clamp.(rand(Normal(L_mean, 0.04), N), 0.0, 1.0)
niche = fill(1.0, M, N)
### Temp params
num_temps = 31
ρ_t= [-0.5000 -0.5000];
Tr=273.15+10; Ed=3.5
input_type = ["constant", "leaching", "chemostat", "self-renewing"]

## community structure: "random" (Dirichlet uptake, random leakage; main text) or
## "modular" (guild uptake and directed leakage, modular_uptake / modular_leakage in micrm_params.jl; settings as in temp_diversity)
structure = "modular"
struct_kw = structure == "modular" ? (; f_u = modular_uptake, f_l = modular_leakage, N_modules = 10, s_ratio = 50.0, n_byproducts = 2:4, s_ratio_l = 20.0) : (;)
out_tag = structure == "modular" ? "_modular" : ""
input_run = 1:3 # constant, leaching, chemostat

### Monod half-saturation constants
Ks_values = Any[0.1, 0.5, 1.0, 2.0, "linear"] # "linear": no Ks, the original linear uptake (same setup, as the baseline)
## task index → Ks: tasks k, k+5, k+10, ... run Ks_values[k]; e.g. only linear: sbatch --array=5-500:5 eff_Ks.sh
num_reps = 100

###################################
# Generate MiCRM parameters
tspan = (0.0, 2.5e10)
x0 = vcat(fill(0.1, N), fill(1, M))
# here we define a callback that terminates integration as soon as system reaches steady state
condition(du, t, integrator) = norm(integrator(t, Val{1})) <= eps() # all consumers and resources at steady state
affect!(integrator) = terminate!(integrator)
cb = DiscreteCallback(condition, affect!)

# Retrieve the environment variable as a string
index_str = ENV["SLURM_ARRAY_TASK_ID"]
# Convert the string to a numeric value (e.g., Integer)
index = parse(Int, index_str) # 1 to num_reps * length(Ks_values)
Ks_idx = (index - 1) % length(Ks_values) + 1
rep = (index - 1) ÷ length(Ks_values) + 1
Ks = Ks_values[Ks_idx]

out_dir = "../data/20261116/Eff_Ks$(out_tag)/"
mkpath(out_dir)

for ρ in input_run
    all_ℵii = Vector{Vector{Float64}}(); all_ℵij = Vector{Vector{Float64}}();
    ## same definitions as cluster/sim_set.jl (survivors: biomass > 1e-7; all_C only for survivors)
    rich = Float64[]; all_sur = Vector{Vector{Int}}(); all_r = Vector{Vector{Float64}}(); all_leading = ComplexF64[]
    all_R = Vector{Vector{Float64}}(); all_C = Vector{Vector{Float64}}()
    all_Shannon = Float64[]; all_Simpson = Float64[] # diversity of survivors: Shannon H = -Σ p ln p, inverse Simpson 1/Σ p² (p = relative biomass)
    for i in range(0, stop = 30, length = 31)
        try
        T = 273.15 + i
        L = draw_L(0.3, N)
        p = generate_params(N, M; f_u=F_u, f_m=F_m, f_ρ=F_ρ, f_ω=F_ω, L=L, T=T, ρ_t=ρ_t, Tr=Tr, Ed=Ed, niche = niche, input_type = input_type[ρ], (Ks isa Number ? (; Ks = Ks) : (;))..., struct_kw...)

        ## run simulation
        prob = ODEProblem(dxx!, x0, tspan, p)
        sol =solve(prob, AutoVern7(Rodas5()), save_everystep = false, callback=cb)

        ## only keep runs that reached steady state (callback terminated) without negative abundances;
        ## with constant supply a resource accumulates without bound if supply exceeds saturated uptake
        sol.retcode == ReturnCode.Terminated || error("no steady state (retcode = $(sol.retcode))")
        minimum(sol.u[end]) > -1e-6 || error("negative abundance at steady state")
        bm = sol.u[end][1:N]
        sur = (1:N)[bm .> 1.0e-7]

        ## getting effective LV coefficients
        p_lv = Eff_LV_params(p=p, sol=sol);
        ℵii = diag(p_lv.ℵ)
        ℵij = [p_lv.ℵ[i, j] for i in 1:N for j in 1:N if i != j]
        ## stability: leading eigenvalue of the effective LV Jacobian
        jac_eigen = eigen(Eff_Lv_Jac(p_lv=p_lv, sol=sol)).values
        leading = jac_eigen[argmax(real.(jac_eigen))]

        push!(all_ℵii, ℵii); push!(all_ℵij, ℵij);
        push!(rich, length(sur)); push!(all_sur, sur); push!(all_r, p_lv.r); push!(all_leading, leading)
        push!(all_R, sol.u[end][N+1:N+M]); push!(all_C, bm[sur])
        pv = bm[sur] ./ sum(bm[sur]); push!(all_Shannon, -sum(pv .* log.(pv))); push!(all_Simpson, 1 / sum(pv .^ 2))
        catch e
        @warn "$(input_type[ρ]), Ks = $(Ks): failed at T = $i" exception = e
        push!(all_ℵii, [NaN]); push!(all_ℵij, [NaN]);
        push!(rich, NaN); push!(all_sur, Int[]); push!(all_r, [NaN]); push!(all_leading, NaN)
        push!(all_R, [NaN]); push!(all_C, [NaN])
        push!(all_Shannon, NaN); push!(all_Simpson, NaN)
        end
    end
    @save joinpath(out_dir, "Eff_iters0_ρ$(ρ)_Ks$(Ks)_rep$(rep).jld2") all_ℵii all_ℵij rich all_sur all_r all_leading all_R all_C all_Shannon all_Simpson
end
