## SI (with the KS test figures): why pooled log|αij| departs from a single normal distribution in the modular communities.
## modular_uptake (micrm_params.jl) puts species i in module ceil(i/10) in every community (10 modules of 10 species, 5 resources each),
## so the pairs of each community split into within-module (i, j in the same module, 9.1% of pairs) and between-module pairs.
##  (a-c) density of log|αij| at 0, 15 and 30 °C, all pairs, with the within- and between-module parts (each weighted by its share
##        of pairs, so they add up to the total) and the single normal fitted to all pairs (red, dashed)
##  (d)   KS distance D to a fitted normal vs temperature: all pairs, within-module, between-module, and αii
## Data: ../data/<SET>/summary_stability_rho_chesson.jld2 (SET = "main" by default; only meaningful for modular sets)
include(joinpath(@__DIR__, "common.jl"))
using HypothesisTests

d = load_vars(check_file(summary_file(SET)), :all_ii_collect_1, :all_ij_collect_1)
mask_bad_α!(d.all_ii_collect_1, d.all_ij_collect_1)
n_off = N*(N-1); module_of(i) = cld(i, 10)
same_pair = [module_of(i) == module_of(j) for i in 1:N for j in 1:N if i != j]   # pair order of all_ℵij (i-major)
frac_within = mean(same_pair)

logabs(x) = (l = log.(abs.(filter(y -> isfinite(y) && y != 0, x))); l[l .> -50])
ksD(l) = ExactOneSampleKSTest(l, fit_mle(Normal, l)).δ
within_mask(n_com) = repeat(same_pair, n_com)

D_all = Float64[]; D_in = Float64[]; D_out = Float64[]; D_ii = Float64[]
dens = Dict{Int, Any}()
for t in 1:num_temps
    x = d.all_ij_collect_1[t]; w = within_mask(length(x) ÷ n_off)
    l_all, l_in, l_out = logabs(x), logabs(x[w]), logabs(x[.!w])
    push!(D_all, ksD(l_all)); push!(D_in, ksD(l_in)); push!(D_out, ksD(l_out)); push!(D_ii, ksD(logabs(d.all_ii_collect_1[t])))
    if Temp_rich[t] in (0, 15, 30)
        grid = range(-22, 3, length = 400)
        k_all = kde(l_all, grid); k_in = kde(l_in, grid); k_out = kde(l_out, grid)
        nf = fit_mle(Normal, l_all)
        dens[Int(Temp_rich[t])] = (x = collect(grid), all = k_all.density, inn = frac_within .* k_in.density, out = (1 - frac_within) .* k_out.density,
                                  fit = pdf.(nf, grid), ratio = exp(median(l_in) - median(l_out)))
    end
end
d = nothing; GC.gc()

col_all = "#015845"; col_in = "#FA8328"; col_out = "#376298"; col_ii = "#8C6BB1"
f = Figure(fontsize = 28, size = (2000, 1050));
for (c, T) in enumerate((0, 15, 30))
    D = dens[T]
    ax = Axis(f[1, c], title = "$(T) °C", xlabel = L"\log(|α_{ij}|)", ylabel = c == 1 ? "Probability Density" : "", xgridvisible = false, ygridvisible = false)
    band!(ax, D.x, zero(D.x), D.out, color = (col_out, 0.35)); band!(ax, D.x, zero(D.x), D.inn, color = (col_in, 0.45))
    lines!(ax, D.x, D.all, color = col_all, linewidth = 3); lines!(ax, D.x, D.fit, color = :red, linewidth = 2.5, linestyle = :dash)
    xlims!(ax, -22, 3); ylims!(ax, 0, nothing)
    text!(ax, 0.03, 0.97, text = "D = $(round(D_all[findfirst(==(T), Temp_rich)], digits = 3))\nwithin/between = $(round(D.ratio, digits = 1))",
          space = :relative, align = (:left, :top), fontsize = 22)
    Label(f[1, c, TopLeft()], "($('a' + c - 1))")
end
Legend(f[1, 4], [PolyElement(color = (col_in, 0.45)), PolyElement(color = (col_out, 0.35)), LineElement(color = col_all, linewidth = 3), LineElement(color = :red, linewidth = 2.5, linestyle = :dash)],
       ["Within-module pairs ($(round(100frac_within, digits = 1))%)", "Between-module pairs", "All pairs", "Normal fit to all pairs"], framevisible = false)
ax = Axis(f[2, 1:3], xlabel = "Temperature (°C)", ylabel = "KS distance D", xgridvisible = false, ygridvisible = false)
for (y, col, lab, ls) in [(D_all, col_all, "αij, all pairs", :solid), (D_in, col_in, "αij, within-module", :solid),
                          (D_out, col_out, "αij, between-module", :solid), (D_ii, col_ii, "αii", :dash)]
    scatterlines!(ax, Temp_rich, y, color = col, linewidth = 3, markersize = 9, linestyle = ls, label = lab)
end
ylims!(ax, 0, nothing)
Legend(f[2, 4], ax, framevisible = false)
Label(f[2, 1, TopLeft()], "(d)")
rowsize!(f.layout, 2, Relative(0.42))
f
save_fig("ks_modules_$(SET)", f)
println("KS D at 0/15/30 °C — all pairs: ", round.(D_all[[1, 16, 31]], digits = 3), "; within: ", round.(D_in[[1, 16, 31]], digits = 3),
        "; between: ", round.(D_out[[1, 16, 31]], digits = 3), "; αii: ", round.(D_ii[[1, 16, 31]], digits = 3))
println("max D: all ", round(maximum(D_all), digits = 3), ", within ", round(maximum(D_in), digits = 3), ", between ", round(maximum(D_out), digits = 3), ", αii ", round(maximum(D_ii), digits = 3))
