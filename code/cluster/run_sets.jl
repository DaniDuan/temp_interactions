## Run sets of the simulations (per-species leakage L_i ~ Normal(L, 0.04), see draw_L; two-digit trait parameters in temp.jl,
## modular structure by default). Every cluster script takes the set name as its first argument, e.g.  sbatch sim_set.sh main
## Outputs on the cluster: ../data/<run date>/<set>/ (simulations and their summary files) and ../results/<run date>/<set>/ (TPC fits of the
## example community); the run date of each set is set_date(set). On the laptop, the figure scripts read the downloaded copies from
## ../data/<set>/ and ../results/<set>/ (analysis/figures/common.jl).
## Llevels: leakage levels 0.1-0.7, fixed L per community. Lrise, Lfall, Lconst: leakage changing with temperature (sim_Lslope.jl).
## chemo_sup1, chemo_sup5, chemo_sup25: few supplied resources.

run_date = "20261116"
kept_sets = Dict("Llevels" => "20261107", "Lrise" => "20261119", "Lfall" => "20261119", "Lconst" => "20261119", "rhoLax" => "20261120", "laxTPC" => "20261120", "rhoLax87" => "20261120")   # Lrise/Lfall/Lconst: sim_Lslope.jl
set_date(name) = get(kept_sets, name, run_date)
input_names = ["constant", "leaching", "chemostat", "self-renewing"]

## modular uptake and directed leakage (micrm_params.jl; settings as in temp_diversity)
modular_kw = (; f_u = modular_uptake, f_l = modular_leakage, N_modules = 10, s_ratio = 50.0, n_byproducts = 2:4, s_ratio_l = 20.0)

## minimal niche overlap (SI section on minimal overlap): each species prefers one resource (Dirichlet weight 100, others 1),
## and each resource is the preferred one of exactly two species (two random permutations of the M resources); random leakage
function minoverlap_uptake(N, M, kw)
    niche = ones(M, N)
    rand_pos = randperm(M); rand_pos_2 = randperm(M)
    for i in 1:N
        niche[i <= M ? rand_pos[i] : rand_pos_2[i - M], i] = 100.0
    end
    u_sum = haskey(kw, :T) ? kw[:tt][:, 1] : fill(2.5, N)
    u = zeros(N, M)
    for i in 1:N
        u[i, :] = rand(Dirichlet(niche[:, i]))
    end
    return u .* u_sum
end

## one entry per set: trade-off ρ_t, leakage L (number, or :levels), input type, structure kwargs
run_sets = Dict(
    "main"       => (ρ_t = -0.5,    L = 0.3, input = "constant",  struct_kw = modular_kw),                  # main text
    "rho0"       => (ρ_t = 0.0,     L = 0.3, input = "constant",  struct_kw = modular_kw),                  # minimal trade-off
    "rho1"       => (ρ_t = -0.9999, L = 0.3, input = "constant",  struct_kw = modular_kw),                  # maximal trade-off (-1 makes the covariance singular)
    "rhoLax"     => (ρ_t = -0.72,   L = 0.3, input = "constant",  struct_kw = modular_kw),                  # trade-off of the Lax et al. 2020 species (Boltzmann fit, Tr = 10 °C)
    "rhoLax87"   => (ρ_t = -0.87,   L = 0.3, input = "constant",  struct_kw = modular_kw),                  # Lax et al. trade-off, unweighted Boltzmann fit (analysis/lax_trade_off.jl)
    "laxTPC"     => (ρ_t = -0.5,    L = 0.3, input = "constant",                                            # uptake TPC distribution of the Lax et al. 2020 species
                     struct_kw = merge(modular_kw, (; E_u = 0.84, Evar_u = 0.17^2, Bvar_u = 0.29^2, ρ_u = -0.72))),   # (mean and SD of E, SD of ln B0, ρ); rest as main
    "leach"      => (ρ_t = -0.5,    L = 0.3, input = "leaching",  struct_kw = modular_kw),
    "chemo"      => (ρ_t = -0.5,    L = 0.3, input = "chemostat", struct_kw = modular_kw),
    "nol_const"  => (ρ_t = -0.5,    L = 0.0, input = "constant",  struct_kw = modular_kw),                  # no leakage
    "nol_leach"  => (ρ_t = -0.5,    L = 0.0, input = "leaching",  struct_kw = modular_kw),
    "nol_chemo"  => (ρ_t = -0.5,    L = 0.0, input = "chemostat", struct_kw = modular_kw),
    "Llevels"    => (ρ_t = -0.5,    L = :levels, input = "constant", struct_kw = modular_kw),               # leakage levels 0.1-0.7
    "random"     => (ρ_t = -0.5,    L = 0.3, input = "constant",  struct_kw = (;)),                         # Dirichlet uptake, random leakage
    "minoverlap" => (ρ_t = -0.5,    L = 0.3, input = "constant",  struct_kw = (; f_u = minoverlap_uptake)), # minimal niche overlap, random leakage
)
## sensitivity to the trait means (log u and log m at Tr = 10 °C): 3 x 3 grid around the empirical means used in temp.jl
## (log m -1.50, log u -0.81), with the empirical medians (log m -1.38, log u -0.70; Smith et al. 2020 data, div_cue_paper/code/empirical_B0_E.R)
## as the upper values and the same step below the mean. The centre of the grid is the main set, so it is not rerun.
um_u = Dict("u092" => -0.92, "u081" => -0.81, "u070" => -0.70)
um_m = Dict("m162" => -1.62, "m150" => -1.50, "m138" => -1.38)
for (nu, bu) in um_u, (nm, bm) in um_m
    (nu, nm) == ("u081", "m150") && continue
    run_sets["um_$(nu)_$(nm)"] = (ρ_t = -0.5, L = 0.3, input = "constant", struct_kw = merge(modular_kw, (; B0_u = bu, B0_m = bm)))
end

## sensitivity to the mean activation energies: 3 x 3 grid of mean E_u and E_m, each range covering the empirical mean and median
## (Smith et al. 2019 meta-analysis, div_cue_paper/data/summary.csv: E_u mean 0.81, median 0.78; E_m mean 0.57, median 0.59).
## The variance of E stays at the main values. None of the nine equals main (0.81, 0.57), so all nine are run.
E_u_vals = Dict("Eu070" => 0.70, "Eu080" => 0.80, "Eu090" => 0.90)
E_m_vals = Dict("Em050" => 0.50, "Em060" => 0.60, "Em070" => 0.70)
for (nu, eu) in E_u_vals, (nm, em) in E_m_vals
    run_sets["E_$(nu)_$(nm)"] = (ρ_t = -0.5, L = 0.3, input = "constant", struct_kw = merge(modular_kw, (; E_u = eu, E_m = em)))
end

## sensitivity to the mean log u₀ and log m₀ at Tr = 10 °C on a round, evenly spaced 3 x 3 grid (step 0.15) covering the empirical mean
## and median (log u₀ mean -0.81, median -0.70; log m₀ mean -1.50, median -1.38; Smith et al. 2020). Step 0.15 keeps CUE at Tr
## (0.7 - exp(log m₀ - log u₀)) positive in every combination (0.03-0.33). The variances stay at the main values. All nine are run.
B0_u_vals = Dict("u095" => -0.95, "u080" => -0.80, "u065" => -0.65)
B0_m_vals = Dict("m165" => -1.65, "m150" => -1.50, "m135" => -1.35)
for (nu, bu) in B0_u_vals, (nm, bm) in B0_m_vals
    run_sets["B0_$(nu)_$(nm)"] = (ρ_t = -0.5, L = 0.3, input = "constant", struct_kw = merge(modular_kw, (; B0_u = bu, B0_m = bm)))
end

## few supplied resources (SI section on few supplied resources): chemostat supply only for the k most complex resources
## (k = 1: a single resource; 5: the first guild; 25: half of the resources), with the same total supply as the chemo set
## (M × Kc = 250) divided equally among them; the other resources have Kc = 0 and enter only as metabolic by-products.
Kc_few(k; M = 50, Kc = 5.0) = vcat(fill(Kc * M / k, k), zeros(M - k))
for k in (1, 5, 25)
    run_sets["chemo_sup$(k)"] = (ρ_t = -0.5, L = 0.3, input = "chemostat", struct_kw = merge(modular_kw, (; Kc = Kc_few(k))))
    kept_sets["chemo_sup$(k)"] = "20261126"
end

L_levels = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]   # set "Llevels": task index → L_levels[(index-1) % 7 + 1]

function get_set(name)
    haskey(run_sets, name) || error("unknown run set '$name'; choose one of: $(join(sort(collect(keys(run_sets))), ", "))")
    return run_sets[name]
end
set_L(s, index) = s.L === :levels ? L_levels[(index - 1) % length(L_levels) + 1] : s.L   # mean leakage of the set (or of the task, for Llevels)
## per-species leakage: L_i ~ Normal(L_mean, L_SD), truncated to [0, 1]; no-leakage sets (L_mean = 0) stay exactly 0.
## The mean uptake u₀ is still set from the mean leakage (temp.jl: u₀ = m₀ / (1 - mean(L) - CUE)).
L_SD = 0.04
draw_L(L_mean, N) = L_mean == 0 ? zeros(N) : clamp.(rand(Normal(L_mean, L_SD), N), 0.0, 1.0)
data_dir(name) = "../data/$(set_date(name))/$(name)/"
results_dir(name) = "../results/$(set_date(name))/$(name)/"
