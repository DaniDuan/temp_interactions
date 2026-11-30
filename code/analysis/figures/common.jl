## Shared setup for the figure scripts. Run every script from code/, e.g.
##   include("analysis/figures/plot_all.jl")                      # every figure of the paper
##   SET = "rho0"; include("analysis/figures/fig_main_dist.jl")   # one figure for one run set
## Data are read from the cluster outputs (cluster/run_sets.jl: data_dir, results_dir):
##   ../data/<set>/summary_stability_rho_chesson.jld2, summary_stability_survivors.jld2, 1com0.jld2
##   ../results/<set>/αii_fitted.csv, αij_fitted.csv, αij_sum_fitted.csv
##   ../data/Eff_Ks_modular/summary_test_Ks.jld2
## Figures are saved to ../results/figures/ (name_<set>.pdf).
code_dir = normpath(joinpath(@__DIR__, "..", ".."))   # code/: all paths below are relative to it
cd(code_dir)
if !@isdefined(COMMON_LOADED)
    include(joinpath(code_dir, "sim_frame.jl"))
    include(joinpath(code_dir, "cluster", "run_sets.jl"))   # run sets, data_dir(set), results_dir(set), get_set(set)
    using ColorSchemes, KernelDensity, Colors
    const COMMON_LOADED = true
end
## On the laptop, the downloaded outputs are kept without run dates: ../data/<set>/ and ../results/<set>/ (on the cluster they are in
## ../data/<run date>/<set>/, as set in cluster/run_sets.jl, which the cluster scripts use)
data_dir(name) = "../data/$(name)/"
results_dir(name) = "../results/$(name)/"
fig_dir = get(ENV, "FIG_DIR", "../results/figures/"); mkpath(fig_dir)   # FIG_DIR: optional other output folder
@isdefined(SET) || (SET = "main")

num_temps = 31; N = 100; M = 50
Temp_rich = range(0, num_temps-1, length = num_temps)
Tr = 273.15 + 10; Ed = 3.5

summary_file(set) = joinpath(data_dir(set), "summary_stability_rho_chesson.jld2")
survivors_file(set) = joinpath(data_dir(set), "summary_stability_survivors.jld2")
## load named variables from a JLD2 file into a NamedTuple, e.g. d = load_vars(summary_file("main"), :all_ii_collect_1)
load_vars(file, names...) = jldopen(f -> NamedTuple{names}(Tuple(f[String(n)] for n in names)), file)
function check_file(file)
    isfile(file) || error("missing $(file): download it from Harvey first (same path under temp_interactions/)")
    return file
end

## traits of the example community of a set (seed 6, as in cluster/single_com.jl), at temperature T
function example_params(set; T = 273.15 + 25)
    s = get_set(set)
    Random.seed!(6)
    L = draw_L(s.L, N)   # per-species leakage, drawn after the seed exactly as in cluster/single_com.jl
    return generate_params(N, M; f_u=F_u, f_m=F_m, f_ρ=F_ρ, f_ω=F_ω, L=L, T=T, ρ_t=[s.ρ_t s.ρ_t], Tr=Tr, Ed=Ed,
                           niche=fill(1.0, M, N), input_type=s.input, s.struct_kw...)
end

## mean ± SE per temperature of pooled values (all species or pairs, all communities)
mean_se(v) = (v = filter(isfinite, v); (mean(v), std(v)/sqrt(length(v))))
mean_se_T(x) = (m = [mean_se(x[t]) for t in 1:length(x)]; (first.(m), last.(m)))

## bound on interaction strength: a community whose interaction matrix has any |α| > α_MAX at a temperature is dropped at that
## temperature (all its α values and α-derived measures set to NaN, so every mean/KDE/variance skips it). Regular values reach |α| ≈ 6
## at 30 °C; larger ones come from a numerically broken matrix (e.g. leach, community 216 at 24 °C: 1332 values with |αij| > 1, up to 72).
## Richness is from the MiCRM simulation and is kept.
const α_MAX = 10.0
## per temperature, a BitVector over communities: true = some |α| > α_MAX (pooled vectors: community c is block c of N or N(N-1) values)
function bad_α_communities(ii, ij)
    n_off = N*(N-1)
    return [(n_com = length(ii[t]) ÷ N;
             [any(x -> !isnan(x) && abs(x) > α_MAX, view(ii[t], (c-1)*N+1:c*N)) ||
              any(x -> !isnan(x) && abs(x) > α_MAX, view(ij[t], (c-1)*n_off+1:c*n_off)) for c in 1:n_com]) for t in 1:length(ii)]
end
## set the flagged communities to NaN in pooled per-pair vectors (block size N(N-1), e.g. dℵij, Chesson) or per-species (N)
function mask_blocks!(bad, x, n)
    for t in 1:length(x), c in findall(bad[t])
        x[t][(c-1)*n+1:c*n] .= NaN
    end
end
## and in per-community vectors (one value per community, e.g. from summary_stability_survivors.jld2)
mask_per_com!(bad, xs...) = for x in xs, t in 1:length(x); x[t][bad[t]] .= NaN; end
## mask αii, αij and any further per-pair vectors in place; returns the flags for masking per-community values loaded later
function mask_bad_α!(ii, ij, pair_vecs...)
    bad = bad_α_communities(ii, ij)
    mask_blocks!(bad, ii, N); mask_blocks!(bad, ij, N*(N-1))
    for x in pair_vecs; mask_blocks!(bad, x, N*(N-1)); end
    n_bad = sum(sum, bad)
    n_bad > 0 && println("dropped $(n_bad) community × temperature case(s) with |α| > $(α_MAX): ",
                         join(["$(Temp_rich[t]) °C: community $(findall(bad[t]))" for t in 1:length(bad) if any(bad[t])], "; "))
    return bad
end

## communities that never reached equilibrium: under constant supply a resource that no surviving consumer takes up keeps accumulating
## (mean R* of 1e10 and more; every settled community has mean R* of about 0.1-0.5). Flagged by mean R* > R_MAX and dropped from every
## measure (richness, stability, α), like the |α| > α_MAX cases. Returns per temperature a BitVector over communities.
const R_MAX = 10.0
function unsettled_communities(set)
    R = load_vars(check_file(survivors_file(set)), :meanR_collect_1).meanR_collect_1
    uns = [isfinite.(R[t]) .& (R[t] .> R_MAX) for t in 1:length(R)]
    n = sum(sum, uns)
    n > 0 && println("dropped $(n) community × temperature case(s) that never reached equilibrium (mean R* > $(R_MAX)): ",
                     join(["$(Temp_rich[t]) °C: community $(findall(uns[t]))" for t in 1:length(uns) if any(uns[t])], "; "))
    return uns
end
## α flags combined with the unsettled flags; also masks the pooled α vectors of the unsettled communities
function add_unsettled!(set, bad, ii, ij, pair_vecs...)
    uns = unsettled_communities(set)
    mask_blocks!(uns, ii, N); mask_blocks!(uns, ij, N*(N-1))
    for x in pair_vecs; mask_blocks!(uns, x, N*(N-1)); end
    return [bad[t] .| uns[t] for t in 1:length(bad)]
end

## colours for 31 temperatures (blue → beige → red), as in the distribution figures
temp_colors = vcat(ColorScheme(range(colorant"#376298", colorant"#ECDFCB", length = 16))[1:16],
                   ColorScheme(range(colorant"#ECDFCB", colorant"#9A2B1A", length = 16))[2:16])
set_label = Dict("main" => "ρ = -0.5", "rho0" => "ρ = 0 (minimal trade-off)", "rho1" => "ρ = -1 (maximal trade-off)",
                 "leach" => "Leaching, L = 0.3", "chemo" => "Chemostat, L = 0.3", "nol_const" => "Constant, L = 0",
                 "nol_leach" => "Leaching, L = 0", "nol_chemo" => "Chemostat, L = 0", "random" => "Random structure",
                 "minoverlap" => "Minimal niche overlap", "Llevels" => "Leakage levels")
save_fig(name, f) = (p = joinpath(fig_dir, name * ".pdf"); save(p, f); println("saved ", p))
