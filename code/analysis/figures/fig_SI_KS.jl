using CairoMakie
using Distributions
using StatsBase   # for ecdf
using LaTeXStrings

## SI KS test for log-normality of αii and αij at each temperature, main run
include(joinpath(@__DIR__, "common.jl"))
using ProgressMeter, Glob, ColorSchemes, KernelDensity, Colors, HypothesisTests
num_temps = 31
N=100; M=50
Temp_rich = range(0, num_temps-1, length = num_temps)

## data: ../data/<SET>/summary_stability_rho_chesson.jld2 from analysis/process_div_sta.jl
@load check_file(summary_file(SET)) all_rich_collect_1 all_ii_collect_1 all_ij_collect_1
mask_bad_α!(all_ii_collect_1, all_ij_collect_1)   # drop communities with |α| > α_MAX (common.jl)

# -----------------------------------------------------------------------
# Cutoff: drop values whose log(|x|) < LOG_CUTOFF.
# These are numerically-degenerate / underflowed values (e.g. ~1e-22 or
# smaller) that are not physically meaningful and were distorting the
# MLE fit (huge sigma, huge D) at a few temperatures.
# -----------------------------------------------------------------------
const LOG_CUTOFF = -50.0

"""
    clean_abs_log(x_raw) -> (x, logx, n_zero, n_cutoff)

Take abs value, drop exact zeros, drop anything with log(|x|) < LOG_CUTOFF,
and return both the cleaned linear values and their logs, plus how many
points were removed at each stage.
"""
function clean_abs_log(x_raw::Vector{Float64}; cutoff::Float64 = LOG_CUTOFF)
    ax = abs.(x_raw)
    n_zero = count(==(0.0), ax)
    ax = ax[ax .> 0]

    logx_all = log.(ax)
    keep = logx_all .> cutoff
    n_cutoff = count(!, keep)

    x = ax[keep]
    logx = logx_all[keep]
    return x, logx, n_zero, n_cutoff
end

# =========================================================================
# alpha_ii: summary table across all 31 temperatures
# =========================================================================

results_ii = DataFrame(index=Int[], mu=Float64[], sigma=Float64[],
                        ks_stat=Float64[], p_value=Float64[],
                        n_zero=Int[], n_cutoff=Int[])

for (i, x_raw) in enumerate(all_ii_collect_1)
    x, logx, n_zero, n_cutoff = clean_abs_log(x_raw)

    # Fit Normal to log(|x|)  <=> fitting LogNormal to |x|
    d_log = fit_mle(Normal, logx)

    # One-sample KS test (same D/p as testing |x| against LogNormal directly)
    test = ExactOneSampleKSTest(logx, d_log)

    push!(results_ii, (i, d_log.μ, d_log.σ, test.δ, pvalue(test), n_zero, n_cutoff))
end

println("=== alpha_ii ===")
println(results_ii)

# =========================================================================
# alpha_ij: summary table across all 31 temperatures
# =========================================================================

results_ij = DataFrame(index=Int[], mu=Float64[], sigma=Float64[],
                        ks_stat=Float64[], p_value=Float64[],
                        n_zero=Int[], n_cutoff=Int[])

for (i, x_raw) in enumerate(all_ij_collect_1)
    x, logx, n_zero, n_cutoff = clean_abs_log(x_raw)

    d_log = fit_mle(Normal, logx)
    test = ExactOneSampleKSTest(logx, d_log)

    push!(results_ij, (i, d_log.μ, d_log.σ, test.δ, pvalue(test), n_zero, n_cutoff))
end

println("=== alpha_ij ===")
println(results_ij)

# -----------------------------------------------------------------------
# Pick which temperature you want to inspect (change this)
# -----------------------------------------------------------------------
i = 26

"""
    ks_panels!(fig, row, x_raw; xlabel, color)

Draw the density/KDE panel and the KS-CDF panel for one dataset into
row `row` of `fig` (columns 1 and 2). Returns the fitted Normal(μ,σ)
in log-space and the KS statistic D.
"""
function ks_panels!(fig, row, x_raw; xlabel, color)
    x, logx, n_zero, n_cutoff = clean_abs_log(x_raw)
    d_log = fit_mle(Normal, logx)

    # --- density / KDE panel
    ax1 = Axis(fig[row, 1], xlabel = xlabel, ylabel = "Probability Density",
               xgridvisible = false, ygridvisible = false)

    hist!(ax1, logx, normalization = :pdf, bins = 80,
          color = (color, 0.3), label = "data (hist)")

    kd = kde(logx)
    lines!(ax1, kd.x, kd.density, color = (color, 0.8), linewidth = 2,
           label = "data (KDE)")

    xs = range(minimum(logx), maximum(logx), length = 400)
    lines!(ax1, xs, pdf.(d_log, xs), color = :red, linewidth = 2,
           label = "fitted Normal(μ, σ)")
    axislegend(ax1, position = :rt)

    # --- KS / CDF panel
    ax2 = Axis(fig[row, 2], xlabel = xlabel, ylabel = "Cumulative probability",
               xgridvisible = false, ygridvisible = false)

    xs_sorted = sort(logx)
    n = length(xs_sorted)
    emp_cdf = (1:n) ./ n
    fit_cdf = cdf.(d_log, xs_sorted)

    lines!(ax2, xs_sorted, emp_cdf, color = color, linewidth = 2, label = "empirical CDF")
    lines!(ax2, xs_sorted, fit_cdf, color = :red, linewidth = 2, linestyle = :dash,
           label = "fitted Normal CDF")

    gaps = abs.(emp_cdf .- fit_cdf)
    idx_max = argmax(gaps)
    D = gaps[idx_max]
    x_at_D = xs_sorted[idx_max]

    vlines!(ax2, [x_at_D], color = :black, linestyle = :dot)
    scatter!(ax2, [x_at_D, x_at_D], [emp_cdf[idx_max], fit_cdf[idx_max]],
             color = :black, markersize = 10)
    text!(ax2, x_at_D, (emp_cdf[idx_max] + fit_cdf[idx_max]) / 2,
          text = " D = $(round(D, digits=4))", align = (:left, :center))
    axislegend(ax2, position = :rb)

    return d_log, D
end

# fig = Figure(size = (1000, 900))

# d_log_ii, D_ii = ks_panels!(fig, 1, all_ii_collect_1[i];
#     xlabel = L"\log(|\alpha_{ii}|)", color = "#FA8328")
# d_log_ij, D_ij = ks_panels!(fig, 2, all_ij_collect_1[i];
#     xlabel = L"\log(|\alpha_{ij}|)", color = "#015845")

# Label(fig[1, 1, TopLeft()], "(a)")
# Label(fig[1, 2, TopLeft()], "(b)")
# Label(fig[2, 1, TopLeft()], "(c)")
# Label(fig[2, 2, TopLeft()], "(d)")

# # save("ks_check_element_$(i).png", fig)
# fig

# =========================================================================
# GRID VERSION: all 31 temperatures at once (KS CDF panel only)
#   -> lets you eyeball the whole series together; broken fits (huge D)
#      will visually jump out as a big gap between the two curves.
# =========================================================================

function ks_grid(all_collect; xlabel, color)
    n_temps = length(all_collect)
    ncols = 6
    nrows = ceil(Int, n_temps / ncols)

    # Layout columns: 1 = "CDF" label, 2 = thin vertical line, 3..(ncols+2) = panels
    # Layout rows:    1..nrows = panels, nrows+1 = thin horizontal line,
    #                 nrows+2 = shared x-axis label
    fig_grid = Figure(size = (ncols * 320 + 90, nrows * 260 + 90))

    for i in 1:n_temps
        x, logx, n_zero, n_cutoff = clean_abs_log(all_collect[i])

        d_log = fit_mle(Normal, logx)

        xs_sorted = sort(logx)
        n = length(xs_sorted)
        emp_cdf = (1:n) ./ n
        fit_cdf = cdf.(d_log, xs_sorted)

        gaps = abs.(emp_cdf .- fit_cdf)
        D = maximum(gaps)

        row = div(i - 1, ncols) + 1
        col = mod(i - 1, ncols) + 1

        temp_c = Temp_rich[i]   # actual temperature in °C for this element (0..30)

        ax = Axis(fig_grid[row, col + 2],
                  title = "$(Int(round(temp_c)))°C",
                  titlesize = 20,
                  xlabel = "", ylabel = "",
                  xgridvisible = false, ygridvisible = false)

        lines!(ax, xs_sorted, emp_cdf, color = color, linewidth = 1.5)
        lines!(ax, xs_sorted, fit_cdf, color = :red, linewidth = 1.5, linestyle = :dash)

        # D value placed inside the panel (bottom-right corner) instead of the title
        text!(ax, 0.95, 0.05, text = "D=$(round(D, digits=3))",
              space = :relative, align = (:right, :bottom), fontsize = 20,
              color = D > 0.05 ? :red : :black)
    end

    # --- Shared y-axis: big rotated "CDF" label + a thin solid vertical line
    Label(fig_grid[1:nrows, 1], "CDF", rotation = pi/2, fontsize = 35,
          tellheight = false, tellwidth = true)
    Box(fig_grid[1:nrows, 2], color = :black)

    # --- Shared x-axis: thin solid horizontal line + big xlabel below it
    Box(fig_grid[nrows + 1, 3:(ncols + 2)], color = :black)
    Label(fig_grid[nrows + 2, 3:(ncols + 2)], xlabel, fontsize = 35,
          tellwidth = false, tellheight = true)

    colsize!(fig_grid.layout, 1, Fixed(40))
    colsize!(fig_grid.layout, 2, Fixed(3))
    rowsize!(fig_grid.layout, nrows + 1, Fixed(3))
    rowsize!(fig_grid.layout, nrows + 2, Fixed(50))
    colgap!(fig_grid.layout, 8)
    rowgap!(fig_grid.layout, 8)

    return fig_grid
end

fig_grid_ii = ks_grid(all_ii_collect_1; xlabel = L"\log(|\alpha_{ii}|)", color = "#FA8328")
save_fig("ks_check_all_temps_grid_ii_$(SET)", fig_grid_ii)
fig_grid_ii

fig_grid_ij = ks_grid(all_ij_collect_1; xlabel = L"\log(|\alpha_{ij}|)", color = "#015845")
save_fig("ks_check_all_temps_grid_ij_$(SET)", fig_grid_ij)
fig_grid_ij
