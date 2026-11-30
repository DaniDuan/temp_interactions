## SI: TPC parameters of the effective αii vs αj≠i in the example community, one row per trade-off: ρ ≈ -1, ρ = -0.5 (main), ρ = 0.
## Densities of log|B0|, E and Tpk of the retained Sharpe-Schoolfield fits (E > 0, B0 > 0, 0 < Tpk < 50 °C, r² > 0.9; keep_fit in tpc_panels.jl),
## with medians (dashed lines and labels). Data: ../results/<set>/αii_fitted.csv, αij_fitted.csv (single_com.jl, fit_ij.jl, collect_ij.jl)
include(joinpath(@__DIR__, "tpc_panels.jl"))
rows = [("rho1", "ρ ≈ -1 (maximal trade-off)"), ("main", "ρ = -0.5"), ("rho0", "ρ = 0 (minimal trade-off)")]
f = Figure(fontsize = 30, size = (1800, 520 * length(rows)));
for (r, (s, title)) in enumerate(rows)
    ii = keep_fit(read_fit(joinpath(results_dir(s), "αii_fitted.csv"))); ij = keep_fit(read_fit(joinpath(results_dir(s), "αij_fitted.csv")))
    println("$(s): retained fits αii $(nrow(ii)), αij $(nrow(ij))")
    Label(f[r, 0], title, fontsize = 32, rotation = pi/2, tellheight = false)
    for (c, (lab, gi, gj, unit)) in enumerate([("log(|B₀|)", log.(ii.B0), log.(ij.B0), ""), ("E (eV)", ii.E, ij.E, " eV"), ("Tₚₖ (°C)", ii.Th .- 273.15, ij.Th .- 273.15, " °C")])
        ax = Axis(f[r, c], xlabel = r == length(rows) ? lab : "", ylabel = c == 1 ? "Probability Density" : "", xlabelsize = 35, ylabelsize = 35, ygridvisible = false, xgridvisible = false)
        top = 1.15 * peak_density([gi, gj]); ylims!(ax, 0, top)
        x_lab = quantile(vcat(gi, gj), 0.97)
        density_median!(ax, gi, "#FA8328", "#FA8328", 0.75*top, x_lab, top; unit = unit)
        density_median!(ax, gj, "#015845", "#015845", 0.6*top, x_lab, top; unit = unit)
        r == 1 && c == 3 && Legend(f[r, c], [[PolyElement(color = (col, 0.6), strokecolor = col, strokewidth = 3)] for col in ["#FA8328", "#015845"]],
                                   [L"α_{ii}", L"α_{i≠j}"], tellheight = false, tellwidth = false, halign = :right, valign = :top, framevisible = false)
        Label(f[r, c, TopLeft()], "($('a' + 3(r-1) + c - 1))")
    end
end
f
save_fig("TPCα_iiij_params_tradeoffs", f)
