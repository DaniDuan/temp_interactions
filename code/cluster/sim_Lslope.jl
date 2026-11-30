include(isfile("./sim_frame.jl") ? "./sim_frame.jl" : "../sim_frame.jl");
include("./run_sets.jl");
## Leakage fraction that changes with temperature (SI section on temperature-dependent leakage; motivated by Sun et al. 2024).
## One community per array task over 0-30 °C, main settings otherwise (ρ = -0.5, constant supply, modular structure):
##   tasks   1-100  Lrise : mean leakage L(T) = 0.1 + 0.02 T      (0.1 at 0 °C → 0.7 at 30 °C)
##   tasks 101-200  Lfall : mean leakage L(T) = 0.7 - 0.02 T      (0.7 at 0 °C → 0.1 at 30 °C)
##   tasks 201-300  Lconst: mean leakage 0.3 at every T          (= main set, same seeds as Lrise/Lfall, for a paired comparison)
##   sbatch sim_Lslope.sh          (array 1-300; 1-200 if the main set is used as the constant reference)
## Species are drawn with mean L = 0.3 exactly as in the main set (so u₀, the trait variances and the leakage directions are the main
## ones), then each species' leakage is shifted by L(T) - 0.3 and its leakage tensor rescaled. Drawing with mean L(T) instead would
## make temp.jl set u₀ = m₀/(1 - L(T) - CUE₀) and scale var(log u₀) with L(T), i.e. change the uptake traits with temperature too.
## Community k at temperature T has the same seed in Lrise, Lfall and Lconst, so the three differ only in the leakage fraction.
## Output: <out_root>/<Lrise|Lfall|Lconst>/Eff_iters0_ρ1_<task>.jld2, same variables as sim_set.jl (+ L_mean_T), so
##   sbatch process_set.sh Lrise 20261119    (and Lfall, Lconst) gives the summary files read by analysis/figures/fig_SI_leakage_slope.jl

out_root = get(ENV, "LSLOPE_OUT", "../data/20261119")   # local test runs: set LSLOPE_OUT to a scratch folder
L_lo, L_hi = 0.1, 0.7; T_hi = 30.0                     # leakage at 0 °C and at T_hi (rise; reversed for fall)
L_ref = 0.3                                            # leakage the species are drawn with (main set)
L_of_T = Dict("Lrise" => T -> L_lo + (L_hi - L_lo) * T / T_hi,
              "Lfall" => T -> L_hi - (L_hi - L_lo) * T / T_hi,
              "Lconst" => T -> L_ref)

index = parse(Int, ENV["SLURM_ARRAY_TASK_ID"])
set_name = ("Lrise", "Lfall", "Lconst")[(index - 1) ÷ 100 + 1]
com = (index - 1) % 100 + 1
s = get_set("main")

N=100
M=50
num_temps = 31
ρ_t = [s.ρ_t s.ρ_t]
Tr=273.15+10; Ed=3.5
niche = fill(1.0, M, N)

tspan = (0.0, 2.5e10)
x0 = vcat(fill(0.1, N), fill(1, M))
condition(du, t, integrator) = norm(integrator(t, Val{1})) <= eps() # all consumers and resources at steady state
affect!(integrator) = terminate!(integrator)
cb = DiscreteCallback(condition, affect!)

rich = Float64[]; all_sur = Vector{Vector{Float64}}();
all_ℵii = Vector{Vector{Float64}}(); all_ℵij = Vector{Vector{Float64}}(); all_ℵij_d = Vector{Vector{Float64}}(); all_uℵij = Vector{Vector{Float64}}(); all_lℵij = Vector{Vector{Float64}}();
all_r = Vector{Vector{Float64}}();
all_u =  Vector{Vector{Float64}}(); all_m =  Vector{Vector{Float64}}();
all_Eu =  Vector{Vector{Float64}}(); all_Em =  Vector{Vector{Float64}}();
all_Tpu =  Vector{Vector{Float64}}(); all_Tpm =  Vector{Vector{Float64}}();
all_Rrela = Vector{Vector{Float64}}(); all_Crela = Vector{Vector{Float64}}(); all_R =  Vector{Vector{Float64}}(); all_C = Vector{Vector{Float64}}();
all_Shannon = Float64[]; all_Simpson = Float64[];
all_jac = Vector{Vector{Float64}}(); all_leading = ComplexF64[];
all_L = Vector{Vector{Float64}}();   # per-species leakage fraction at each temperature
L_mean_T = Float64[]                 # target mean leakage L(T)

for i in range(0, stop = num_temps-1, length = num_temps)
    Lm = L_of_T[set_name](i); push!(L_mean_T, Lm)
    Random.seed!(10_000 * com + Int(i))   # same species in Lrise, Lfall and Lconst
    L0 = draw_L(L_ref, N)
    try
    T = 273.15 + i
    p = generate_params(N, M; f_u=F_u, f_m=F_m, f_ρ=F_ρ, f_ω=F_ω, L=L0, T=T, ρ_t=ρ_t, Tr=Tr, Ed=Ed, niche = niche, input_type = s.input, s.struct_kw...)
    if Lm != L_ref   # shift each species' leakage fraction and rescale its leakage tensor (directions unchanged)
        L = clamp.(L0 .+ (Lm - L_ref), 0.0, 0.99)
        l = p.l .* reshape(L ./ L0, N, 1, 1)
        p = merge(p, (l = l, λ = reshape(sum(l, dims = 3), N, M), L = L))
    end
    push!(all_L, p.L)

    prob = ODEProblem(dxx!, x0, tspan, p)
    sol =solve(prob, AutoVern7(Rodas5()), save_everystep = false, callback=cb)
    bm = sol.u[end][1:N]

    sur = (1:N)[bm .> 1.0e-7]
    N_s = length(sur)
    R_t = sol.u[end][N+1:N+M]
    R_rela = R_t ./ sum(R_t)
    C_t = bm[bm .> 1.0e-7]
    C_rela = C_t ./ sum(C_t)
    Shannon = -sum(C_rela .* log.(C_rela)); Simpson = 1 / sum(C_rela .^ 2)

    p_lv = Eff_LV_params(p=p, sol=sol);
    ℵii = diag(p_lv.ℵ)
    ℵij = [p_lv.ℵ[i, j] for i in 1:N for j in 1:N if i != j]
    ℵij_d = [p_lv.ℵ[i, j]/diag(p_lv.ℵ)[i] for i in 1:N for j in 1:N if i != j]
    uℵij = [p_lv.ℵ[i, j] for i in 1:N for j in 1:N if j > i]
    lℵij = [p_lv.ℵ[j, i] for i in 1:N for j in 1:N if j > i]

    LV_jac = Eff_Lv_Jac(p_lv=p_lv, sol=sol)
    jac_eigen = eigen(LV_jac).values
    leading = jac_eigen[argmax(real.(jac_eigen))]

    push!(rich, N_s); push!(all_sur, sur);
    push!(all_ℵii, ℵii); push!(all_ℵij, ℵij); push!(all_ℵij_d, ℵij_d); push!(all_uℵij, uℵij); push!(all_lℵij, lℵij);
    push!(all_r, p_lv.r);
    push!(all_u, vec(sum(p.u, dims = 2))); push!(all_m, p.m);
    push!(all_Eu, p.E[:,1]); push!(all_Em, p.E[:,2]);
    push!(all_Tpu, p.Tp[:,1]); push!(all_Tpm, p.Tp[:,2]);
    push!(all_Rrela, R_rela); push!(all_Crela, C_rela); push!(all_R, R_t); push!(all_C, C_t);
    push!(all_Shannon, Shannon); push!(all_Simpson, Simpson);
    push!(all_jac, vcat(LV_jac...)); push!(all_leading, leading);
    catch e
    @warn "$(set_name), task $(index): failed at T = $(i) °C" exception = e
    length(all_L) < length(L_mean_T) && push!(all_L, [NaN])
    push!(rich, NaN); push!(all_sur, [NaN]);
    push!(all_ℵii, [NaN]); push!(all_ℵij, [NaN]); push!(all_ℵij_d, [NaN]); push!(all_uℵij, [NaN]); push!(all_lℵij, [NaN]);
    push!(all_r, [NaN]);
    push!(all_u, [NaN]); push!(all_m, [NaN]);
    push!(all_Eu, [NaN]); push!(all_Em, [NaN]);
    push!(all_Tpu, [NaN]); push!(all_Tpm, [NaN]);
    push!(all_Rrela, [NaN]); push!(all_Crela, [NaN]); push!(all_R, [NaN]); push!(all_C, [NaN]);
    push!(all_Shannon, NaN); push!(all_Simpson, NaN);
    push!(all_jac, [NaN]); push!(all_leading, NaN);
    end
end

out_dir = joinpath(out_root, set_name); mkpath(out_dir)
@save joinpath(out_dir, "Eff_iters0_ρ1_$(index).jld2") rich all_sur all_ℵii all_ℵij all_ℵij_d all_uℵij all_lℵij all_r all_u all_m all_Eu all_Em all_Tpu all_Tpm all_Rrela all_Crela all_R all_C all_Shannon all_Simpson all_jac all_leading all_L L_mean_T
