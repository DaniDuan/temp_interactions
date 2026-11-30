## SI: asymptotic stability across temperature, for one run set (SET, default "main"):
##  (a) asymptotic resilience -Re λmax of the ELV Jacobian diag(C*) α of the survivors
##  (b) return time 1 / (-Re λmax)
## Line: geometric mean across communities; band: geometric mean ×/÷ geometric SD (exp of mean and SD of log(-Re λmax)), linear axes,
## as in dominance_survivors panel d. (b) is exactly the reciprocal of (a).
## Communities with |α| > α_MAX or that never reached equilibrium are dropped (common.jl).
## Data: summary_stability_survivors.jld2 (λmax, mean R*)
include(joinpath(@__DIR__, "common.jl"))
s = load_vars(check_file(survivors_file(SET)), :all_leading_collect_1, :meanR_collect_1)
uns = [isfinite.(s.meanR_collect_1[t]) .& (s.meanR_collect_1[t] .> R_MAX) for t in 1:num_temps]
has_mx = jldopen(f -> haskey(f, "maxabsα_collect_1"), survivors_file(SET))
bad = has_mx ? (mx = load_vars(survivors_file(SET), :maxabsα_collect_1).maxabsα_collect_1; [uns[t] .| (mx[t] .> α_MAX) for t in 1:num_temps]) : uns
n_unstable = sum(sum(.!bad[t] .& (real.(s.all_leading_collect_1[t]) .>= 0)) for t in 1:num_temps)
println("dropped $(sum(sum, bad)) community × temperature case(s) (|α| > $(α_MAX) or never reached equilibrium); unstable among the rest: $(n_unstable)")

## per community log(-Re λmax); geometric mean and geometric SD per temperature
lres = [(re = real.(s.all_leading_collect_1[t]); filter(isfinite, [(!bad[t][c] && re[c] < 0) ? log(-re[c]) : NaN for c in eachindex(re)])) for t in 1:num_temps]
lm = mean.(lres); lsd = std.(lres)

f = Figure(fontsize = 32, size = (1600, 750));
for (k, (sgn, col, ylab)) in enumerate([(1, "#376298", L"\text{Asymptotic resilience } (-\mathrm{Re}\,λ_{max})"),
                                        (-1, "#C25E8B", L"\text{Return time } (1/(-\mathrm{Re}\,λ_{max}))")])
    ax = Axis(f[1, k], xlabel = "Temperature (°C)", ylabel = ylab, ylabelsize = 34, xgridvisible = false, ygridvisible = false)
    m = exp.(sgn .* lm); g = exp.(lsd)   # geometric mean and geometric SD (as in dominance_survivors panel d)
    band!(ax, Temp_rich, m ./ g, m .* g, color = (col, 0.3), label = "geometric SD")
    lines!(ax, Temp_rich, m, color = (col, 0.9), linewidth = 5, label = "geometric mean")
    axislegend(ax, position = k == 1 ? :lt : :rt, framevisible = false)
    Label(f[1, k, TopLeft()], "($('a' + k - 1))", padding = (0, 0, 25, 0))
end
colgap!(f.layout, 40)
f
save_fig("return_rate_time_$(SET)", f)
println("asymptotic resilience (geometric mean) at 0/15/30 °C: ", round.(exp.(lm[[1, 16, 31]]), sigdigits = 3),
        "; return time: ", round.(exp.(-lm[[1, 16, 31]]), sigdigits = 3), "; geometric SD: ", round.(exp.(lsd[[1, 16, 31]]), sigdigits = 3))
