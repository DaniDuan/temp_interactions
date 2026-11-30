## Every figure and the TPC-fit table of the paper. From code/:  include("analysis/figures/plot_all.jl")
## Each line can also be run on its own, e.g.  SET = "main"; include("analysis/figures/fig_main_dist.jl")
## Figures go to ../results/figures/. A figure whose data are missing stops with "missing <file>"; the ones after it still run.
d_fig = @__DIR__
## each figure runs in its own Julia process, so the large summary arrays of one figure are freed before the next
## (in one session they pile up and the laptop runs out of memory); same Julia and project as this session
function run_fig(script, set = "main"; pre = "")
    println("\n===== $(script) ($(set)) $(pre) =====")
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) -e "SET = \"$(set)\"; $(pre) include(\"$(joinpath(d_fig, script))\")"`
    ok = success(pipeline(cmd, stdout = stdout, stderr = stderr))
    ok || println("SKIPPED $(script) ($(set)): see the error above (usually a data file not available)")
end

## main text (Fig. 1 is a schematic). The SI figure of the empirical distributions of B0 and E is made in R: Rscript analysis/empirical_B0_E.R
run_fig("fig_main_TPC.jl")                 # Fig. 2: TPCs of effective interactions (example community)
run_fig("fig_main_dist.jl")                # Fig. 3: distributions and means of αii, αj≠i and their ratio
run_fig("fig_main_richness.jl")            # Fig. 4: stability and richness (temp_vs_richness_and_stability_stable_main)

## SI
run_fig("fig_SI_local_runs.jl")            # SI: MiCRM vs ELV dynamics, KS without thermal constraints, trait TPCs and trade-off
run_fig("fig_SI_KS.jl")                    # SI: KS tests for log-normality of αii and αij
run_fig("fig_SI_KS_modules.jl")            # SI: within- and between-module components of αij
run_fig("fig_SI_abundance.jl")             # SI: equilibrium consumer and resource abundances
run_fig("fig_SI_iiij_params.jl")           # SI: TPC parameters of αii and αj≠i
run_fig("fig_SI_return_rate_time.jl")      # SI: asymptotic resilience and return time
run_fig("fig_SI_diversity.jl")             # SI: diversity and evenness
run_fig("fig_SI_TPC_inputs.jl")            # SI: TPCs under constant, leaching and chemostat supply, with and without leakage
run_fig("fig_SI_dist_inputs.jl")           # SI: interaction distributions under the same six settings
run_fig("fig_SI_Monod.jl")                 # SI: Monod (saturating) uptake
run_fig("fig_SI_structure.jl")             # SI: minimal niche overlap and random structure
run_fig("fig_SI_leakage.jl")               # SI: leakage levels 0.1-0.7
run_fig("fig_SI_leakage_biomass.jl")       # SI: total biomass and resource abundance at the leakage levels
run_fig("fig_SI_leakage_slope.jl")         # SI: leakage fraction changing with temperature
run_fig("fig_SI_um_means.jl"; pre = "GRID = \"B0\";")   # SI: mean normalisation constants of uptake and respiration
run_fig("fig_SI_um_means.jl"; pre = "GRID = \"E\";")    # SI: mean activation energies of uptake and respiration
run_fig("fig_SI_rho_sensitivity.jl")       # SI: thermal generalist-specialist trade-off, with Lax et al. (2020) data
run_fig("fig_SI_supply_interactions.jl")   # SI: interactions with few supplied resources
run_fig("fig_SI_supply_richness.jl")       # SI: richness with few supplied resources
run_fig("fig_SI_example_community.jl")     # SI: all TPCs of αii and Σ αij of the example community
run_fig("table_SI_TPC_fits.jl")            # SI: report of the TPC fits
