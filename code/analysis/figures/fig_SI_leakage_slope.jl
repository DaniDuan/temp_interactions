## SI leakage fraction changing with temperature (cluster/sim_Lslope.jl): the four panels of alpha_leakage_levels.pdf
## (leakage_panels.jl) for mean leakage rising 0.1 → 0.7 over 0-30 °C (Lrise), falling 0.7 → 0.1 (Lfall) and constant 0.3 (Lconst,
## same species; the main set instead if Lconst was not run). Inset in (a): the mean leakage fraction of each set against temperature.
## Data: ../data/<set>/summary_stability_rho_chesson.jld2 (sbatch process_set.sh <set> on the cluster)
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "leakage_panels.jl"))
slope_dir(set) = haskey(ENV, "LSLOPE_DIR") && set != "main" ? joinpath(ENV["LSLOPE_DIR"], set) : data_dir(set)   # local tests only
ref_set = isfile(joinpath(slope_dir("Lconst"), "summary_stability_rho_chesson.jld2")) ? "Lconst" : "main"
sets = [("Lrise", "Rising leakage (0.1 → 0.7)", "#9A2B1A"), ("Lfall", "Falling leakage (0.7 → 0.1)", "#376298"),
        (ref_set, "Constant leakage (0.3)", :gray30)]
L_T = Dict("Lrise" => 0.1 .+ 0.02 .* Temp_rich, "Lfall" => 0.7 .- 0.02 .* Temp_rich, ref_set => fill(0.3, num_temps))

f = Figure(fontsize = 35, size = (2000, 1600));
axs = leak_axes(f)
for (set, lab, col) in sets
    dir = slope_dir(set)
    d = load_vars(check_file(joinpath(dir, "summary_stability_rho_chesson.jld2")), :all_ii_collect_1, :all_ij_collect_1, :dℵij_collect_1)
    bad = mask_bad_α!(d.all_ii_collect_1, d.all_ij_collect_1, d.dℵij_collect_1)
    R = load_vars(check_file(joinpath(dir, "summary_stability_survivors.jld2")), :meanR_collect_1).meanR_collect_1   # unsettled, as add_unsettled!
    uns = [isfinite.(R[t]) .& (R[t] .> R_MAX) for t in 1:num_temps]
    mask_blocks!(uns, d.all_ii_collect_1, N); mask_blocks!(uns, d.all_ij_collect_1, N*(N-1)); mask_blocks!(uns, d.dℵij_collect_1, N*(N-1))
    n_com = length(d.all_ii_collect_1[1]) ÷ N
    cv = leak_curves(d.all_ii_collect_1, d.all_ij_collect_1, d.dℵij_collect_1, 1:n_com)
    leak_lines!(axs, cv, col; label = lab, linestyle = set == ref_set ? :dash : :solid)
    println(rpad(set, 7), "($(n_com) communities): αii peak at $(Temp_rich[argmax(abs.(cv.ii[1]))]) °C, |αj≠i| peak at $(Temp_rich[argmax(abs.(cv.ij[1]))]) °C, ",
            "αij/αii min at $(Temp_rich[argmin(cv.ratio[1])]) °C; % αij > 0 at 0/15/30 °C ", round.(cv.pos[1][[1, 16, 31]], digits = 2))
end
## inset: mean leakage fraction against temperature, bottom left of (a) (αii is near 0 there)
ins = Axis(f[1, 1], width = Relative(0.34), height = Relative(0.36), halign = 0.16, valign = 0.2, xlabel = "T (°C)", title = "Mean leakage", titlesize = 28, titlefont = :regular,
           xlabelsize = 28, ylabelsize = 28, xticklabelsize = 24, yticklabelsize = 24, xticks = [0, 15, 30], yticks = [0.1, 0.3, 0.5, 0.7],
           ygridvisible = false, xgridvisible = false, backgroundcolor = :white)
for (set, _, col) in sets
    lines!(ins, Temp_rich, L_T[set], color = col, linewidth = 3, linestyle = set == ref_set ? :dash : :solid)
end
ylims!(ins, 0, 0.8); translate!(ins.blockscene, 0, 0, 10)
Legend(f[3, 1:2], axs[1], orientation = :horizontal, framevisible = false)
f
save_fig("alpha_leakage_slope", f)
