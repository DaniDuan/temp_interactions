## SI figures from the example community of a set (default "main"):
##  (1) densities of the fitted TPC parameters log|B0|, E and Tpk of αii vs αj≠i
##  (2) all 100 αii TPCs and all 100 Σ_j αij TPCs with their fits
include(joinpath(@__DIR__, "tpc_panels.jl"))
D = tpc_data(SET)
ii, ij = keep_fit(D.ii), keep_fit(D.ij)

## (1) parameter densities, αii (orange) vs αj≠i (green)
f = Figure(fontsize = 30, size = (1800, 550));
for (c, (lab, gi, gj, unit)) in enumerate([("log(|B₀|)", log.(ii.B0), log.(ij.B0), ""), ("E", ii.E, ij.E, " eV"), ("Tₚₖ", ii.Th .- 273.15, ij.Th .- 273.15, " °C")])
    ax = Axis(f[1, c], xlabel = lab, ylabel = c == 1 ? "Probability Density" : "", xlabelsize = 35, ylabelsize = 35, ygridvisible = false, xgridvisible = false)
    top = 1.15 * peak_density([gi, gj]); ylims!(ax, 0, top)
    x_lab = quantile(vcat(gi, gj), 0.97)
    density_median!(ax, gi, "#FA8328", "#FA8328", 0.75*top, x_lab, top; unit = unit)
    density_median!(ax, gj, "#015845", "#015845", 0.6*top, x_lab, top; unit = unit)
    c == 3 && Legend(f[1, c], [[PolyElement(color = (col, 0.6), strokecolor = col, strokewidth = 3)] for col in ["#FA8328", "#015845"]],
                     [L"α_{ii}", L"α_{i≠j}"], tellheight = false, tellwidth = false, halign = :right, valign = :top, framevisible = false)
end
f
save_fig("TPCα_iiij_params_$(SET)", f)

## (2) 100 TPCs on a 10 x 10 grid: data (points) and fitted Sharpe-Schoolfield curve (line)
function tpc_grid(series, fits, col)
    f = Figure(fontsize = 14, size = (1800, 1700))
    for i in 1:N
        ax = Axis(f[(i-1) ÷ 10 + 1, (i-1) % 10 + 1], xticks = [0, 10, 20, 30], ygridvisible = false, xgridvisible = false)
        y = abs.([series[t][i] for t in 1:num_temps_1c])
        scatter!(ax, Temp_1c, y, color = ("#5676A5", 0.7), markersize = 6)
        par = collect(fits[i, 1:4])
        all(par .== 0) || lines!(ax, Temp_1c, abs.(temp_SS(temp_1c, par)), color = (col, 0.9), linewidth = 2)
    end
    Label(f[11, 1:10], "Temperature (°C)", fontsize = 30); Label(f[1:10, 0], "|α|", fontsize = 30, rotation = pi/2)
    return f
end
f = tpc_grid(D.ℵii, D.ii, "#FA8328"); display(f)
save_fig("TPCαii_all_$(SET)", f)
sums = load_vars(joinpath(data_dir(SET), "1com0.jld2"), :all_ℵij_sum).all_ℵij_sum
f = tpc_grid(sums, read_fit(joinpath(results_dir(SET), "αij_sum_fitted.csv")), "#015845"); display(f)
save_fig("TPCαij_sum_all_$(SET)", f)
