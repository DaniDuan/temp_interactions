## SI table: report of the Sharpe–Schoolfield fits to the temperature dependence of the effective interactions in the example community
## of the main set (N = 100, M = 50, 38 temperatures from 0 to 37 °C; cluster/single_com.jl, fit_ij.jl, collect_ij.jl).
##   converged: a fit was returned (failed fits are stored as B0 = E = 0 with AIC = Inf);
##   peak within 0-37 °C: the simulated |α| is largest below 37 °C, i.e. the curve peaks inside the simulated range (from 1com0.jld2);
##   fits are bounded (B0 ≥ 0, E ≥ 0, E_D > E, 0 ≤ T_pk ≤ 100 °C; fitting.jl); among fits with r² > 0.9, those with T_pk outside 0-50 °C are excluded (E ≤ 0 and B0 ≤ 0 are still checked but no longer occur); the rest are retained.
## Values are medians with interquartile ranges in brackets.
## Data: ../results/main/αii_fitted.csv, αij_fitted.csv (columns B0, E, T_pk [K], E_D, AIC, r²) and ../data/main/1com0.jld2.
## Output: ../results/figures/table_TPC_fits.tex.  usage (from code/): include("analysis/figures/table_SI_TPC_fits.jl")
include(joinpath(@__DIR__, "common.jl"))
using DelimitedFiles, Printf

g3(x) = @sprintf("%#.3g", x)   # three significant figures, trailing zeros kept
mq(v) = "$(g3(median(v))) [$(g3(quantile(v, 0.25))), $(g3(quantile(v, 0.75)))]"
## percentage: whole numbers for αii (100 curves), one decimal for αij
pct(n, tot) = tot == 100 ? "$(n) ($(round(Int, 100n/tot))\\%)" : @sprintf("%d (%.1f\\%%)", n, 100n/tot)

function fit_report(kind)
    F = readdlm(check_file(joinpath(results_dir("main"), "$(kind)_fitted.csv")), ',')
    B0, E, Tc, Ed, AIC, r2 = F[:, 1], F[:, 2], F[:, 3] .- 273.15, F[:, 4], F[:, 5], F[:, 6]
    conv = isfinite.(AIC) .& .!((B0 .== 0) .& (E .== 0))
    X = reduce(hcat, first(load_vars(check_file(joinpath(data_dir("main"), "1com0.jld2")), Symbol("all_ℵ$(kind[end-1:end])"))))   # rows: species or pairs
    n_T = size(X, 2)
    peak_in = count(r -> argmax(abs.(X[r, :])) < n_T, 1:size(X, 1))
    good = conv .& (r2 .> 0.9)
    eneg = good .& (E .<= 0); bneg = good .& (B0 .<= 0); tlo = good .& (Tc .<= 0); thi = good .& (Tc .>= 50)
    exc = eneg .| bneg .| tlo .| thi; ret = good .& .!exc
    n = length(B0)
    return (n = n, conv = pct(sum(conv), n), peak = pct(peak_in, n), r2c = mq(r2[conv]), good = pct(sum(good), sum(conv) == n ? n : sum(conv)),   # share of the converged fits
            eneg = sum(eneg), bneg = sum(bneg), tlo = sum(tlo), thi = sum(thi), exc = sum(exc), ret = pct(sum(ret), n),
            r2r = mq(r2[ret]), Er = mq(E[ret]), Tr = mq(Tc[ret]), Edr = mq(Ed[ret]))
end
a, b = fit_report("αii"), fit_report("αij")
row(lab, x, y) = rpad(lab, 39) * "& $(x) & $(y) \\\\\n"
tex = """
\\begin{table}[H]
\\centering
\\caption{\\textbf{Report of TPC fittings.} Sharpe--Schoolfield fits to the temperature dependence of the effective interactions in the example community
(\$N = 100\$ consumers, \$M = 50\$ resources, 38 temperatures from 0 to 37\\,\$^\\circ\$C), with parameters bounded to
\$B_0 \\ge 0\$, \$E \\ge 0\$, \$E_D > E\$ and 0--100\\,\$^\\circ\$C for \$T_{pk}\$. Of the fits with \$r^2 > 0.9\$, those with
\$T_{pk}\$ outside 0--50\\,\$^\\circ\$C were excluded. Values are medians with interquartile ranges in brackets.}
\\label{tab:tpc_fits}
\\begin{tabular}{lcc}
\\toprule
 & \$\\alpha_{ii}\$ & \$\\alpha_{ij}\$ (\$j \\neq i\$)  \\\\
\\midrule
""" *
row("Curves fitted", a.n, b.n) * row("Fits converged", a.conv, b.conv) * row("Peak within 0--37\\,\$^\\circ\$C", a.peak, b.peak) *
row("\$r^2\$ (converged fits)", a.r2c, b.r2c) * row("Fits with \$r^2 > 0.9\$", a.good, b.good) *
"\\midrule\n\\multicolumn{3}{l}{Excluded among fits with \$r^2 > 0.9\$} \\\\\n" *
row("\\quad \$T_{pk} \\le 0\\,^\\circ\$C", a.tlo, b.tlo) * row("\\quad \$T_{pk} \\ge 50\\,^\\circ\$C", a.thi, b.thi) *
row("\\quad Total excluded", a.exc, b.exc) * "\\midrule\n" *
row("Fits retained", a.ret, b.ret) * row("\\quad \$r^2\$", a.r2r, b.r2r) * row("\\quad \$E\$ (eV)", a.Er, b.Er) *
row("\\quad \$T_{pk}\$ (\$^\\circ\$C)", a.Tr, b.Tr) * row("\\quad \$E_D\$ (eV)", a.Edr, b.Edr) *
"\\bottomrule\n\\end{tabular}\n\\end{table}\n"
out = joinpath(fig_dir, "table_TPC_fits.tex")
write(out, tex); println(tex); println("saved ", out)
