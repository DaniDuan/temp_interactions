## SI (few supplied resources): species richness against temperature, one panel per supply level (run sets chemo, chemo_sup25, chemo_sup5,
## chemo_sup1; mean ± SE across communities), each with an inset of richness against the relative limitation ratio (αij/ri)/(αjj/rj) among
## surviving pairs, one point per temperature (means across communities, ± SE in both directions), coloured by temperature (temp_colors,
## common.jl); corr = Pearson correlation of the means. Communities with |α| > α_MAX or mean R* > R_MAX are dropped from the ratio (common.jl).
## Data: ../data/<set>/summary_stability_survivors.jld2 (analysis/process_div_sta.jl); for a set whose survivors summary has no
## chesson_sur_collect_1 (chemo), the ratio is computed from the pooled summary_stability_rho_chesson.jld2 (large file).
## Output: ../results/figures/richness_supply_levels.pdf.  usage (from code/): include("analysis/figures/fig_SI_supply_richness.jl")
include(joinpath(@__DIR__, "common.jl"))
supply_sets = [("chemo", "All 50 resources", :black), ("chemo_sup25", "Half (25 resources)", "#376298"),
               ("chemo_sup5", "One guild (5 resources)", "#E4A33A"), ("chemo_sup1", "Single resource", "#9A2B1A")]
function chesson_sur_from_pooled(set)
    println("$(set): computing the relative limitation ratio from summary_stability_rho_chesson.jld2 (large file)")
    d = load_vars(check_file(summary_file(set)), :dℵij_chesson_collect_1, :all_sur_collect_1)
    pairs_ij = [(i, j) for i in 1:N for j in 1:N if j != i]; n_pair = length(pairs_ij)
    return [[begin
                 alive = falses(N); alive[d.all_sur_collect_1[t][c]] .= true
                 v = view(d.dℵij_chesson_collect_1[t], (c-1)*n_pair+1:c*n_pair)
                 q = filter(y -> isfinite(y) && -100 <= y <= 100, [v[k] for (k, (i, j)) in enumerate(pairs_ij) if alive[i] && alive[j]])
                 isempty(q) ? NaN : mean(q)
             end for c in 1:length(d.all_sur_collect_1[t])] for t in 1:num_temps]
end

T = 0:30
inset_pos = Dict("chemo" => (0.5, 0.22), "chemo_sup25" => (0.5, 0.22), "chemo_sup5" => (0.2, 0.9), "chemo_sup1" => (0.2, 0.9))
fig = Figure(fontsize = 35, size = (2100, 1500))
for (k, (s, lab, col)) in enumerate(supply_sets)
    file = check_file(survivors_file(s))
    d = load_vars(file, :all_rich_collect_1, :maxabsα_collect_1, :meanR_collect_1)
    ch = jldopen(f -> haskey(f, "chesson_sur_collect_1") ? f["chesson_sur_collect_1"] : nothing, file)
    ch === nothing && (ch = chesson_sur_from_pooled(s))
    keep(t, c) = isfinite(d.maxabsα_collect_1[t][c]) && d.maxabsα_collect_1[t][c] <= α_MAX && !(d.meanR_collect_1[t][c] > R_MAX)
    r = d.all_rich_collect_1
    m = [mean(filter(isfinite, r[t])) for t in 1:31]; e = [(v = filter(isfinite, r[t]); std(v)/sqrt(length(v))) for t in 1:31]
    qv = [filter(isfinite, [keep(t, c) ? ch[t][c] : NaN for c in eachindex(ch[t])]) for t in 1:31]
    q = mean.(qv); qe = [std(v)/sqrt(length(v)) for v in qv]

    g = fig[(k-1) ÷ 2 + 1, (k-1) % 2 + 1]
    ax = Axis(g,
              ylabelsize = 40, xlabelsize = 40, ygridvisible = false, xgridvisible = false)
    Label(g[1, 1, TopLeft()], "($('a' + k - 1))", font = :bold, padding = (0, 10, 10, 0))
    band!(ax, T, m .- e, m .+ e, color = (col, 0.25)); lines!(ax, T, m, color = col, linewidth = 4, label = lab)
    axislegend(ax, position = k <= 2 ? :lt : :rb, framevisible = false, labelsize = 30)   # supply level, in empty space

    hx, vy = inset_pos[s]
    ins = Axis(g, width = Relative(0.34), height = Relative(0.36), halign = hx, valign = vy,
               xlabel = "Relative limitation ratio", ylabel = "Richness", xlabelsize = 26, ylabelsize = 26,
               xticklabelsize = 20, yticklabelsize = 20, xticks = WilkinsonTicks(3), yticks = WilkinsonTicks(3),
               ygridvisible = false, xgridvisible = false, backgroundcolor = :white)
    translate!(ins.scene, 0, 0, 10); translate!(ins.blockscene, 0, 0, 10)
    tc = temp_colors[1:31]
    errorbars!(ins, q, m, qe, direction = :x, color = tc, whiskerwidth = 6, linewidth = 1.5)
    errorbars!(ins, q, m, e, direction = :y, color = tc, whiskerwidth = 6, linewidth = 1.5)
    scatter!(ins, q, m, color = tc, markersize = 14, strokewidth = 0.5, strokecolor = :grey30)
    rc = round(cor(q, m), digits = 2)
    text!(ins, 0.97, 0.95, text = "corr = $(rc)", space = :relative, align = (:right, :top), fontsize = 22)
    println(rpad(s, 12), " richness peaks at ", T[argmax(m)], " °C; corr(ratio, richness) over temperature means = ", rc, "; max SE of ratio ", round(maximum(qe), digits = 4))
end
Label(fig[3, 1:2], "Temperature (°C)", fontsize = 42, tellwidth = false)   # one x label for all panels
Label(fig[1:2, 0], "Richness", fontsize = 42, rotation = pi/2, tellheight = false)   # one y label for all panels
rowgap!(fig.layout, 2, 0)
Colorbar(fig[1:2, 3], colormap = temp_colors, limits = (0, 30), label = "Temperature (°C) in insets", labelsize = 34, height = Relative(0.6))
save_fig("richness_supply_levels", fig)
