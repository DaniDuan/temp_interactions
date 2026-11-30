## SI robustness figure: effect of temperature on effective interactions under constant, leaching and chemostat supply,
## without (L = 0) and with leakage (L = 0.3). Per row: (a) mean αii and αj≠i (± SE), (b) log|αii| and (c) log|αj≠i| per temperature
include(joinpath(@__DIR__, "common.jl"))

## densities of log|α| per temperature (small), so only one set's large arrays are in memory at a time
function log_kdes(data_by_T)
    out = Vector{Any}(undef, num_temps)
    for i in 1:num_temps
        x = log.(abs.(data_by_T[i])); x = x[isfinite.(x)]
        out[i] = isempty(x) ? nothing : kde(x; npoints = 300, boundary = (-22.0, 3.0))
    end
    return out
end
function set_summary(s)
    d = load_vars(check_file(summary_file(s)), :all_ii_collect_1, :all_ij_collect_1)
    print("  $(s): "); mask_bad_α!(d.all_ii_collect_1, d.all_ij_collect_1); println()   # |α| > α_MAX (common.jl)
    ii, ii_e = mean_se_T(d.all_ii_collect_1); ij, ij_e = mean_se_T(d.all_ij_collect_1)
    out = (ii = ii, ii_e = ii_e, ij = ij, ij_e = ij_e, kd_ii = log_kdes(d.all_ii_collect_1), kd_ij = log_kdes(d.all_ij_collect_1))
    d = nothing; GC.gc()
    return out
end
function dist_panel!(ax, kds)
    for (i, kd) in enumerate(kds)
        kd === nothing && continue
        lines!(ax, kd.x, kd.density, color = (temp_colors[i], 0.6), linewidth = 2)
        poly!(ax, kd.x, kd.density, color = (temp_colors[i], 0.2))
    end
end

blocks = [("Without Leakage", ["nol_const", "nol_leach", "nol_chemo"]), ("With Leakage (L = 0.3)", ["main", "leach", "chemo"])]
row_names = ["Constant Resource", "Leaching Resource", "Chemostat Resource"]
function input_figure(title, sets)
    f = Figure(fontsize = 28, size = (1800, 1500))
    for (r, s) in enumerate(sets)
        println("  loading $(s)"); D = set_summary(s)
        Label(f[r, 0], row_names[r], fontsize = 36, rotation = pi/2, tellheight = false)
        ax = Axis(f[r, 1], xlabel = "Temperature (°C)", ylabel = "α")
        band!(ax, Temp_rich, D.ii .- D.ii_e, D.ii .+ D.ii_e, color = ("#FA8328", 0.2)); lines!(ax, Temp_rich, D.ii, color = ("#FA8328", 0.9), linewidth = 4, label = L"α_{ii}")
        band!(ax, Temp_rich, D.ij .- D.ij_e, D.ij .+ D.ij_e, color = ("#015845", 0.2)); lines!(ax, Temp_rich, D.ij, color = ("#015845", 0.9), linewidth = 4, label = L"α_{i≠j}")
        axislegend(ax, position = :lb)
        ax = Axis(f[r, 2], limits = ((-22.0, 3.0), nothing), xlabel = L"\log(|α_{ii}|)", ylabel = "Probability Density"); dist_panel!(ax, D.kd_ii)
        ax = Axis(f[r, 3], limits = ((-22.0, 3.0), nothing), xlabel = L"\log(|α_{i≠j}|)", ylabel = "Probability Density"); dist_panel!(ax, D.kd_ij)
        for c in 1:3; Label(f[r, c, TopLeft()], "($('a' + 3(r-1) + c - 1))"); end
    end
    Colorbar(f[1:3, 4], colorrange = [0, 30], colormap = temp_colors, label = "Temperature")
    Label(f[0, 1:3], title, fontsize = 45, font = :bold, tellwidth = false)
    save_fig("distα_inputs_" * (occursin("Without", title) ? "nol" : "L03"), f)
    return f
end
for (title, sets) in blocks
    display(input_figure(title, sets))
end
