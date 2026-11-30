## Richness, stability and interaction-ratio figures for one run set:
## SET = "main", "rho0" or "rho1". Data: ../data/<SET>/summary_stability_*.jld2 from analysis/process_div_sta.jl
include(joinpath(@__DIR__, "common.jl"))

@load check_file(summary_file(SET)) all_rich_collect_1 all_ii_collect_1 all_ij_collect_1 all_leading_collect_1 dℵij_collect_1 dℵij_chesson_collect_1 all_sur_collect_1
## drop communities with |α| > α_MAX (common.jl) from every α-based measure, incl. the Jacobian eigenvalue; richness is kept
bad_α = mask_bad_α!(all_ii_collect_1, all_ij_collect_1, dℵij_collect_1, dℵij_chesson_collect_1)
bad_α = add_unsettled!(SET, bad_α, all_ii_collect_1, all_ij_collect_1, dℵij_collect_1, dℵij_chesson_collect_1)   # + communities that never reached equilibrium
mask_per_com!(bad_α, all_leading_collect_1, all_rich_collect_1)


n_com = length(all_rich_collect_1[1]); n_pair = N*(N-1)
## communities that failed at a temperature are stored as NaN (process_div_sta.jl) and are skipped in every mean below
var_logαij_com = [filter(isfinite, [var(log.(abs.(all_ij_collect_1[t][(i-1)*n_pair+1:i*n_pair]))) for i in 1:n_com]) for t in 1:num_temps]
αij_ρ1_var = mean.(var_logαij_com)
αij_err_ρ1_var = [std(v)/sqrt(length(v)) for v in var_logαij_com]
rich_ρ1, rich_err_ρ1 = mean_se_T(all_rich_collect_1)
sta_1 = [(l = filter(isfinite, real.(all_leading_collect_1[t])); sum(l .< 0)/length(l)) for t in 1:num_temps]   # failed runs (NaN) not counted
αij_d_1 = [mean(filter(x -> isfinite(x) && -100 <= x <= 100, dℵij_collect_1[t])) for t in 1:num_temps]
αij_d_err_1 = [std(filter(x -> isfinite(x) && -100 <= x <= 100, dℵij_collect_1[t]))/sqrt(length(filter(x -> isfinite(x) && -100 <= x <= 100, dℵij_collect_1[t]))) for t in 1: num_temps]

##################################################
# f0: variance of the effective growth rates r and of the interspecific interactions αij across temperature
# per-community variance over all N species (r) or all N(N-1) pairs (αij), then mean ± SE across communities;
# raw variances (r can be negative, so no log); var(αij) on a log axis (it rises ~10^4-fold over 0-30 °C). var_r_collect_1 is written by analysis/process_div_sta.jl (rerun it if missing)
var_αij_com = [[var(all_ij_collect_1[t][(c-1)*n_pair+1:c*n_pair]) for c in 1:n_com] for t in 1:num_temps]
var_αij = [mean(filter(isfinite, var_αij_com[t])) for t in 1:num_temps]
var_αij_err = [(v = filter(isfinite, var_αij_com[t]); std(v)/sqrt(length(v))) for t in 1:num_temps]
var_r_com = jldopen(f -> haskey(f, "var_r_collect_1") ? f["var_r_collect_1"] : nothing, check_file(survivors_file(SET)))
if var_r_com === nothing
    @warn "var_r_collect_1 not in summary_stability_survivors.jld2: rerun analysis/process_div_sta.jl on the cluster; f0 skipped"
else
    var_r = [mean(filter(isfinite, var_r_com[t])) for t in 1:num_temps]
    var_r_err = [(v = filter(isfinite, var_r_com[t]); std(v)/sqrt(length(v))) for t in 1:num_temps]

    f0 = Figure(fontsize = 35, size = (1000, 800));
    ax1 = Axis(f0[1,1], xlabel = "Temperature (°C)", ylabel = L"\mathrm{var}(r)", xlabelsize = 45, ylabelsize = 45, ygridvisible = true, xgridvisible = true)
    ax2 = Axis(f0[1,1], ylabel = L"\mathrm{var}(α_{ij})", yscale = log10, yaxisposition = :right, yticklabelalign = (:left, :center), xlabelsize = 45, ylabelsize = 45, ygridvisible = false, xgridvisible = false, xticklabelsvisible = false, xlabelvisible = false)
    hidespines!(ax2)
    band!(ax1, Temp_rich, var_r .- var_r_err, var_r .+ var_r_err, color = ("#376298", 0.3))
    lines!(ax1, Temp_rich, var_r, color = ("#376298", 0.9), linewidth = 5)
    band!(ax2, Temp_rich, var_αij .- var_αij_err, var_αij .+ var_αij_err, color = ("#FA8328", 0.3))
    lines!(ax2, Temp_rich, var_αij, color = ("#FA8328", 0.8), linewidth = 5)
    linkxaxes!(ax1, ax2)
    hi = maximum(var_r .+ var_r_err); lo = minimum(var_r .- var_r_err); ylims!(ax1, nothing, hi + 0.3*(hi - lo))   # headroom for the legend
    hi = maximum(var_αij .+ var_αij_err); lo = minimum(var_αij .- var_αij_err); ylims!(ax2, lo / 1.5, hi * (hi/lo)^0.3)   # same on the log axis
    l1 = [LineElement(color = ("#376298", 0.9), linewidth = 5)]
    l2 = [LineElement(color = ("#FA8328", 0.8), linewidth = 5)]
    Legend(f0[1,1], [l1, l2], [L"\mathrm{var}(r)", L"\mathrm{var}(α_{ij})"], tellheight = false, tellwidth = false, halign = :center, valign = :top, framevisible = false)
    display(f0)
    save_fig("temp_vs_var_r_alpha_$(SET)", f0)
end


# per-community mean of the Chesson ratio, then mean ± SE across communities (n = number of communities)
pairs_ij = [(i, j) for i in 1:N for j in 1:N if j != i]   # same pair order as dℵij_chesson in process_div_sta.jl
function com_mean_se(x; sur = nothing)
    n_pair = length(pairs_ij)
    com_means = Float64[]
    for c in 1:length(x)÷n_pair
        v = x[(c-1)*n_pair+1:c*n_pair]
        if sur !== nothing   # keep only pairs where both species survived
            alive = falses(N); alive[sur[c]] .= true
            v = v[[alive[i] && alive[j] for (i, j) in pairs_ij]]
        end
        v = filter(y -> isfinite(y) && -100 <= y <= 100, v)
        isempty(v) || push!(com_means, mean(v))
    end
    return mean(com_means), std(com_means)/sqrt(length(com_means))
end
## survivor pairs only: about half of all pairs have r_i and r_j of opposite sign (effective r < 0 for many excluded species
## in the modular communities), so the all-pair mean is a near-zero mix of ± values and no longer follows richness
chesson_all = [com_mean_se(dℵij_chesson_collect_1[t]; sur = all_sur_collect_1[t]) for t in 1:num_temps]
αij_chesson_d_1 = first.(chesson_all)
αij_chesson_d_err_1 = last.(chesson_all)

## row sum of the Chesson ratio for each species i: Σ_{j≠i} (αᵢⱼ/rᵢ)/(αⱼⱼ/rⱼ), averaged over the species of a community,
## then mean ± SE across communities; all species by default, or only surviving i and j with sur = all_sur_collect_1[t]
## (same ±100 filter as com_mean_se: with all species, r near 0 gives a few huge ratios)
function com_rowsum_se(x; sur = nothing)
    n_row = N - 1   # pairs are ordered i-major (pairs_ij), so row i is x[(i-1)*(N-1)+1 : i*(N-1)]
    n_pair = length(pairs_ij)
    com_means = Float64[]
    for c in 1:length(x)÷n_pair
        v = x[(c-1)*n_pair+1:c*n_pair]
        any(isfinite, v) || continue   # community failed at this temperature
        alive = trues(N)
        if sur !== nothing
            length(sur[c]) >= 2 || continue
            alive = falses(N); alive[sur[c]] .= true
        end
        rows = [(cols = [j for j in 1:N if j != i]; w = v[(i-1)*n_row+1:i*n_row][alive[cols]]; sum(filter(y -> isfinite(y) && -100 <= y <= 100, w))) for i in (1:N)[alive]]
        push!(com_means, mean(rows))
    end
    return mean(com_means), std(com_means)/sqrt(length(com_means))
end
chesson_rowsum = [com_rowsum_se(dℵij_chesson_collect_1[t]; sur = all_sur_collect_1[t]) for t in 1:num_temps]   # surviving i and j only
αij_chesson_sum_1 = first.(chesson_rowsum)
αij_chesson_sum_err_1 = last.(chesson_rowsum)

# f = Figure(fontsize = 35, size = (2100, 800));
# # (a) richness and variation in α
# ax1 = Axis(f[1,1], xlabel = "Temperature (°C)", ylabel = "Richness", xlabelsize = 45, ylabelsize = 45, ygridvisible = true, xgridvisible = true)
# ax2 = Axis(f[1,1], ylabel = "Variation in α", yaxisposition = :right, yticklabelalign = (:left, :center), xlabelsize = 45, ylabelsize = 45, ygridvisible = false, xgridvisible = false, xticklabelsvisible = false, xlabelvisible = false)
# hidespines!(ax2)
# lines!(ax1, Temp_rich, rich_ρ1, color =( "#015845", 0.9), linewidth = 5, label = "")
# band!(ax1, Temp_rich, rich_ρ1 .- rich_err_ρ1 , rich_ρ1.+ rich_err_ρ1, color = ("#015845", 0.3))
# lines!(ax2, Temp_rich, αij_ρ1_var, color = ("#FA8328",0.8), linewidth = 5, label = "")
# band!(ax2, Temp_rich, αij_ρ1_var .- αij_err_ρ1_var , αij_ρ1_var.+ αij_err_ρ1_var, color = ("#FA8328", 0.3))
# linkxaxes!(ax1,ax2)
# l1 = [LineElement(color = ("#FA8328", 0.8), linestyle = nothing, linewidth = 5)]
# l2 = [LineElement(color = ("#015845", 0.9), linestyle = nothing, linewidth = 5)]
# Legend(f[1,1], [l1, l2], tellheight = false, tellwidth = false, [ L"var(log(|α_{j≠i}|))", "Richness"], halign = :left, valign = :top, framevisible = false) # "ƒc-ƒo"
# Label(f[1,1, TopLeft()], "(a)")

# # (b) stability and inter-intraspecific interaction ratio
# ax3 = Axis(f[1,2], xlabel = "Temperature (°C)", ylabel = "Probability of Stability", xlabelsize = 45, ylabelsize = 45, ygridvisible = true, xgridvisible = true)
# ax4 = Axis(f[1,2], ylabel = "Inter-intraspecific Interaction Ratio\n(αᵢⱼ/αᵢᵢ for j = 1,...,N)", yaxisposition = :right, yticklabelalign = (:left, :center), xlabelsize = 45, ylabelsize = 45, ygridvisible = false, xgridvisible = false, xticklabelsvisible = false, xlabelvisible = false)
# hidespines!(ax4)
# lines!(ax3, Temp_rich, sta_1, color =( "#376298", 0.9), linewidth = 5, label = "")
# lines!(ax4, Temp_rich, αij_d_1, color = ("#F8BA17",0.8), linewidth = 5, label = "")
# band!(ax4, Temp_rich, αij_d_1 .- αij_d_err_1 , αij_d_1.+ αij_d_err_1, color = ("#F8BA17", 0.3))
# linkxaxes!(ax3,ax4)
# # lines!(ax4, [0, 30], [1, 1], linestyle = :dash, color = ("#4F363E", 0.9), linewidth = 2)
# # text!(ax4, 24.5, 1.05, text = L"↑ α_{j≠i} > α_{ii}", align = (:right, :center),fontsize = 30)
# # text!(ax4, 24.5, 0.95, text = L"↓ α_{j≠i} < α_{ii}", align = (:right, :center),fontsize = 30)
# l3 = [LineElement(color = ("#F8BA17", 0.8), linestyle = nothing, linewidth = 5)]
# l4 = [LineElement(color = ("#376298", 0.9), linestyle = nothing, linewidth = 5)]
# Legend(f[1,2], [l3, l4], tellheight = false, tellwidth = false, [ L"\overline{α_{j≠i}/α_{ii}} ", "p(Stability)"], halign = :left, valign = :top, framevisible = false) # "ƒc-ƒo"
# Label(f[1,2, TopLeft()], "(b)")
# colgap!(f.layout, 60)
# f
# # # save("../results/temp_vs_richness_and_stability.pdf", f)


##################################################
# richness counted only with stable communities (real part of leading eigenvalue < 0)
sta_mask_1 = [real.(all_leading_collect_1[t]) .< 0 for t in 1:num_temps]
rich_sta_ρ1 = [mean(all_rich_collect_1[t][sta_mask_1[t]]) for t in 1: num_temps]
rich_sta_err_ρ1 = [std(all_rich_collect_1[t][sta_mask_1[t]])/sqrt(sum(sta_mask_1[t])) for t in 1: num_temps]
rich_hi = maximum(rich_sta_ρ1 .+ rich_sta_err_ρ1); rich_lo = minimum(rich_sta_ρ1 .- rich_sta_err_ρ1)
rich_top = rich_hi + 0.3*(rich_hi - rich_lo)   # upper y limit for the richness axes, leaves room for the legend

f2 = Figure(fontsize = 35, size = (2100, 800));
# (a) richness of stable communities and variation in α
ax1 = Axis(f2[1,1], xlabel = "Temperature (°C)", ylabel = "Richness", xlabelsize = 45, ylabelsize = 45, ygridvisible = true, xgridvisible = true)
ax2 = Axis(f2[1,1], ylabel = "Variance in Interspecific \n Interactions", yaxisposition = :right, yticklabelalign = (:left, :center), xlabelsize = 45, ylabelsize = 45, ygridvisible = false, xgridvisible = false, xticklabelsvisible = false, xlabelvisible = false)
hidespines!(ax2)
lines!(ax1, Temp_rich, rich_sta_ρ1, color =( "#015845", 0.9), linewidth = 5, label = "")
band!(ax1, Temp_rich, rich_sta_ρ1 .- rich_sta_err_ρ1 , rich_sta_ρ1.+ rich_sta_err_ρ1, color = ("#015845", 0.3))
lines!(ax2, Temp_rich, αij_ρ1_var, color = ("#FA8328",0.8), linewidth = 5, label = "")
band!(ax2, Temp_rich, αij_ρ1_var .- αij_err_ρ1_var , αij_ρ1_var.+ αij_err_ρ1_var, color = ("#FA8328", 0.3))
linkxaxes!(ax1,ax2)
l1 = [LineElement(color = ("#FA8328", 0.8), linestyle = nothing, linewidth = 5)]
l2 = [LineElement(color = ("#015845", 0.9), linestyle = nothing, linewidth = 5)]
Legend(f2[1,1], [l1, l2], tellheight = false, tellwidth = false, [ L"var(log(|α_{j≠i}|))", "Richness (stable)"], halign = :left, valign = :top, framevisible = false) # "ƒc-ƒo"
Label(f2[1,1, TopLeft()], "(a)")

# (b) stability and inter-intraspecific interaction ratio
ax3 = Axis(f2[1,2], xlabel = "Temperature (°C)", ylabel = "Probability of Stability", xlabelsize = 45, ylabelsize = 45, ygridvisible = true, xgridvisible = true)
ax4 = Axis(f2[1,2], ylabel = "Mean Inter-intraspecific \n Interaction Ratio", yaxisposition = :right, yticklabelalign = (:left, :center), xlabelsize = 45, ylabelsize = 45, ygridvisible = false, xgridvisible = false, xticklabelsvisible = false, xlabelvisible = false)
hidespines!(ax4)
lines!(ax3, Temp_rich, sta_1, color =( "#376298", 0.9), linewidth = 5, label = "")
ylims!(ax3, 0, 1.25) # full 0-1 scale (nearly all communities are stable), room for the legend
lines!(ax4, Temp_rich, αij_d_1, color = ("#F8BA17",0.8), linewidth = 5, label = "")
band!(ax4, Temp_rich, αij_d_1 .- αij_d_err_1 , αij_d_1.+ αij_d_err_1, color = ("#F8BA17", 0.3))
linkxaxes!(ax3,ax4)
# lines!(ax4, [0, 30], [1, 1], linestyle = :dash, color = ("#4F363E", 0.9), linewidth = 2)
# text!(ax4, 24.5, 1.05, text = L"↑ α_{j≠i} > α_{ii}", align = (:right, :center),fontsize = 30)
# text!(ax4, 24.5, 0.95, text = L"↓ α_{j≠i} < α_{ii}", align = (:right, :center),fontsize = 30)
l3 = [LineElement(color = ("#F8BA17", 0.8), linestyle = nothing, linewidth = 5)]
l4 = [LineElement(color = ("#376298", 0.9), linestyle = nothing, linewidth = 5)]
Legend(f2[1,2], [l3, l4], tellheight = false, tellwidth = false, [ L"\overline{α_{j≠i}/α_{ii}} ", "p(Stability)"], halign = :left, valign = :top, framevisible = false) # "ƒc-ƒo"
Label(f2[1,2, TopLeft()], "(b)")
colgap!(f2.layout, 60)
f2
# save_fig("temp_vs_richness_and_stability_stable_$(SET)", f2)   # replaced by the two-panel version at the end of this script


##################################################
# stable richness with three right-hand axes (mean ± SE across communities): Chesson's relative limitation ratio (αᵢⱼ/rᵢ)/(αⱼⱼ/rⱼ)
# over pairs of surviving species, and over all species the inter-intraspecific ratio αᵢⱼ/αᵢᵢ (no r) and the variance of log|αᵢⱼ|
αij_d_all = [com_mean_se(dℵij_collect_1[t]) for t in 1:num_temps]   # per-community mean αᵢⱼ/αᵢᵢ, all species
αij_d_all_1 = first.(αij_d_all); αij_d_all_err_1 = last.(αij_d_all)
## variance of log|αᵢⱼ| over all pairs: αij_ρ1_var and αij_err_ρ1_var from the top of the script (same as distα_rho_v9)

## the three measures: (values, SE, colour, axis label, legend label)
right_series = [(αij_chesson_d_1, αij_chesson_d_err_1, "#8273AC", "Relative Limitation Ratio", L"\overline{(α_{ij}/r_i)/(α_{jj}/r_j)} \text{ (survivors)}"),
                (αij_d_all_1, αij_d_all_err_1, "#F8BA17", "Inter-intraspecific Ratio", L"\overline{α_{ij}/α_{ii}}"),
                (αij_ρ1_var, αij_err_ρ1_var, "#FA8328", "Variance in Interactions", L"\mathrm{var}(\log|α_{ij}|)")]
## y limits with headroom on top for the legend
padlims(y, e) = (y_hi = maximum(y .+ e); y_lo = minimum(y .- e); (y_lo - 0.05*(y_hi - y_lo), y_hi + 0.3*(y_hi - y_lo)))
## extra series on an invisible axis over the main panel g[1,1], its y axis shown by a zero-width axis in column `col_k` of g
function overlay_axis!(g, ax_main, col_k, lims, ylab)
    ax_d = Axis(g[1,1], ygridvisible = false, xgridvisible = false); hidedecorations!(ax_d); hidespines!(ax_d)
    linkxaxes!(ax_main, ax_d); ylims!(ax_d, lims)
    ax_y = Axis(g[1, col_k], width = 0, yaxisposition = :right, ylabel = ylab, ylabelsize = 38, ygridvisible = false, xgridvisible = false)
    hidexdecorations!(ax_y); hidespines!(ax_y, :t, :b, :l); ylims!(ax_y, lims)
    return ax_d
end

f3 = Figure(fontsize = 35, size = (2700, 850));
ga = f3[1,1] = GridLayout(); gb = f3[1,2] = GridLayout()

## (a) stable richness and the three measures against temperature
ax1 = Axis(ga[1,1], xlabel = "Temperature (°C)", ylabel = "Richness", xlabelsize = 45, ylabelsize = 45, ygridvisible = true, xgridvisible = true)
lines!(ax1, Temp_rich, rich_sta_ρ1, color =( "#015845", 0.9), linewidth = 5, label = "")
band!(ax1, Temp_rich, rich_sta_ρ1 .- rich_sta_err_ρ1 , rich_sta_ρ1.+ rich_sta_err_ρ1, color = ("#015845", 0.3))
ylims!(ax1, nothing, rich_top) # headroom so the legend clears the richness peak
legend_lines = [[LineElement(color = ("#015845", 0.9), linewidth = 5)]]; legend_labels = Any["Richness (stable)"]
for (k, (y, e, col, ylab, leg)) in enumerate(right_series)
    ax_d = overlay_axis!(ga, ax1, k+1, padlims(y, e), ylab)
    band!(ax_d, Temp_rich, y .- e, y .+ e, color = (col, 0.3)); lines!(ax_d, Temp_rich, y, color = (col, 0.9), linewidth = 5)
    push!(legend_lines, [LineElement(color = (col, 0.9), linewidth = 5)]); push!(legend_labels, leg)
end
Legend(ga[1,1], legend_lines, legend_labels, tellheight = false, tellwidth = false, halign = :center, valign = :top, framevisible = false, nbanks = 2, labelsize = 28)
colgap!(ga, 1, 10); colgap!(ga, 2, 25); colgap!(ga, 3, 25)
Label(ga[1,1, TopLeft()], "(a)")

## (b) each measure against stable richness, one point per temperature (mean ± SE in both directions);
## corr = Pearson correlation of the 31 temperature means with richness
axb = Axis(gb[1,1], xlabel = "Richness (stable)", ylabel = right_series[1][4], xlabelsize = 45, ylabelsize = 45, ygridvisible = true, xgridvisible = true)
legend_mk = []; legend_lb = Any[]
for (k, (y, e, col, ylab, leg)) in enumerate(right_series)
    ax = k == 1 ? axb : overlay_axis!(gb, axb, k, padlims(y, e), ylab)
    k == 1 && ylims!(axb, padlims(y, e))
    errorbars!(ax, rich_sta_ρ1, y, e, color = (col, 0.8), whiskerwidth = 8, linewidth = 2)
    errorbars!(ax, rich_sta_ρ1, y, rich_sta_err_ρ1, direction = :x, color = (col, 0.8), whiskerwidth = 8, linewidth = 2)
    scatter!(ax, rich_sta_ρ1, y, color = (col, 0.9), markersize = 16)
    corr_S = cor(rich_sta_ρ1, y)   # Pearson correlation with richness (r and ρ are taken by growth rates and trait correlation)
    push!(legend_mk, MarkerElement(marker = :circle, color = (col, 0.9), markersize = 18))
    leg_inner = leg.s[2:end-1]   # legend label without its $ delimiters, so label and r form one LaTeX string
    push!(legend_lb, L"%$(leg_inner), \; \mathrm{corr} = %$(round(corr_S, digits = 2))")
end
Legend(gb[1,1], legend_mk, legend_lb, tellheight = false, tellwidth = false, halign = :center, valign = :top, framevisible = false, labelsize = 28)
colgap!(gb, 1, 25); colgap!(gb, 2, 25)
Label(gb[1,1, TopLeft()], "(b)")
colgap!(f3.layout, 1, 80)
f3
save_fig("temp_vs_relative_limitation_ratio_$(SET)", f3)


##################################################
# row sum of the relative limitation ratio per species (survivors): Σⱼ (αᵢⱼ/rᵢ)/(αⱼⱼ/rⱼ), with stable richness
f3s = Figure(fontsize = 35, size = (1000, 800));
ax1 = Axis(f3s[1,1], xlabel = "Temperature (°C)", ylabel = "Richness", xlabelsize = 45, ylabelsize = 45, ygridvisible = true, xgridvisible = true)
ax2 = Axis(f3s[1,1], ylabel = "Summed Relative Limitation\nRatio", yaxisposition = :right, yticklabelalign = (:left, :center), xlabelsize = 45, ylabelsize = 45, ygridvisible = false, xgridvisible = false, xticklabelsvisible = false, xlabelvisible = false)
hidespines!(ax2)
lines!(ax1, Temp_rich, rich_sta_ρ1, color =( "#015845", 0.9), linewidth = 5, label = "")
band!(ax1, Temp_rich, rich_sta_ρ1 .- rich_sta_err_ρ1 , rich_sta_ρ1.+ rich_sta_err_ρ1, color = ("#015845", 0.3))
band!(ax2, Temp_rich, αij_chesson_sum_1 .- αij_chesson_sum_err_1 , αij_chesson_sum_1.+ αij_chesson_sum_err_1, color = ("#8273AC", 0.3))
lines!(ax2, Temp_rich, αij_chesson_sum_1, color = ("#8273AC",0.8), linewidth = 5, label = "")
linkxaxes!(ax1,ax2)
ylims!(ax1, nothing, rich_top) # headroom so the legend clears the richness peak
sum_hi = maximum(αij_chesson_sum_1 .+ αij_chesson_sum_err_1); sum_lo = minimum(αij_chesson_sum_1 .- αij_chesson_sum_err_1)
ylims!(ax2, nothing, sum_hi + 0.3*(sum_hi - sum_lo)) # same headroom on the ratio axis
l1 = [LineElement(color = ("#8273AC", 0.8), linestyle = nothing, linewidth = 5)]
l2 = [LineElement(color = ("#015845", 0.9), linestyle = nothing, linewidth = 5)]
Legend(f3s[1,1], [l1, l2], tellheight = false, tellwidth = false, [ L"\overline{\sum_{j≠i} (α_{ij}/r_i)/(α_{jj}/r_j)} \text{ (survivors)}", "Richness (stable)"], halign = :center, valign = :top, framevisible = false)
f3s
save_fig("temp_vs_relative_limitation_rowsum_$(SET)", f3s)


##################################################
# f3 with the peak richness temperature and the minimum ratio temperature marked
T_rich_peak = Temp_rich[argmax(rich_sta_ρ1)]
T_ratio_min = Temp_rich[argmin(αij_chesson_d_1)]

f4 = Figure(fontsize = 35, size = (1000, 800));
ax1 = Axis(f4[1,1], xlabel = "Temperature (°C)", ylabel = "Richness", xlabelsize = 45, ylabelsize = 45, ygridvisible = true, xgridvisible = true)
ax2 = Axis(f4[1,1], ylabel = "Mean Relative Limitation\nRatio (survivors)", yaxisposition = :right, yticklabelalign = (:left, :center), xlabelsize = 45, ylabelsize = 45, ygridvisible = false, xgridvisible = false, xticklabelsvisible = false, xlabelvisible = false)
hidespines!(ax2)
if T_rich_peak == T_ratio_min   # same temperature: one shared marker
    vlines!(ax1, [T_rich_peak], linestyle = :dash, color = ("#4F363E", 0.9), linewidth = 3)
    text!(ax1, T_rich_peak, rich_lo, text = "$(Int(T_rich_peak))°C", align = (:left, :center), offset = (10, 0), color = "#4F363E", fontsize = 30)
else
    vlines!(ax1, [T_rich_peak], linestyle = :dash, color = ("#015845", 0.9), linewidth = 3)
    vlines!(ax1, [T_ratio_min], linestyle = :dash, color = ("#8273AC", 0.9), linewidth = 3)
    text!(ax1, T_rich_peak, rich_lo, text = "$(Int(T_rich_peak))°C", align = (T_rich_peak < T_ratio_min ? :right : :left, :center), offset = (T_rich_peak < T_ratio_min ? -10 : 10, 0), color = "#015845", fontsize = 30)
    text!(ax1, T_ratio_min, rich_lo, text = "$(Int(T_ratio_min))°C", align = (T_ratio_min < T_rich_peak ? :right : :left, :center), offset = (T_ratio_min < T_rich_peak ? -10 : 10, 0), color = "#8273AC", fontsize = 30)
end
lines!(ax1, Temp_rich, rich_sta_ρ1, color =( "#015845", 0.9), linewidth = 5, label = "")
band!(ax1, Temp_rich, rich_sta_ρ1 .- rich_sta_err_ρ1 , rich_sta_ρ1.+ rich_sta_err_ρ1, color = ("#015845", 0.3))
band!(ax2, Temp_rich, αij_chesson_d_1 .- αij_chesson_d_err_1 , αij_chesson_d_1.+ αij_chesson_d_err_1, color = ("#8273AC", 0.3))
lines!(ax2, Temp_rich, αij_chesson_d_1, color = ("#8273AC",0.8), linewidth = 5, label = "")
linkxaxes!(ax1,ax2)
ylims!(ax1, nothing, rich_top) # headroom so the legend clears the richness peak
l1 = [LineElement(color = ("#8273AC", 0.8), linestyle = nothing, linewidth = 5)]
l2 = [LineElement(color = ("#015845", 0.9), linestyle = nothing, linewidth = 5)]
Legend(f4[1,1], [l1, l2], tellheight = false, tellwidth = false, [ L"\overline{(α_{ij}/r_i)/(α_{jj}/r_j)}", "Richness (stable)"], halign = :center, valign = :top, framevisible = false)
f4
save_fig("temp_vs_relative_limitation_ratio_peaks_$(SET)", f4)


##################################################
# (a) stability with the inter-intraspecific ratio, (b) Chesson's ratio with stable richness
f5 = Figure(fontsize = 35, size = (2100, 800));
# (a) stability and inter-intraspecific interaction ratio
ax1 = Axis(f5[1,1], xlabel = "Temperature (°C)", ylabel = "Probability of Stability", xlabelsize = 45, ylabelsize = 45, ygridvisible = true, xgridvisible = true)
ax2 = Axis(f5[1,1], ylabel = "Mean Inter-intraspecific \n Interaction Ratio", yaxisposition = :right, yticklabelalign = (:left, :center), xlabelsize = 45, ylabelsize = 45, ygridvisible = false, xgridvisible = false, xticklabelsvisible = false, xlabelvisible = false)
hidespines!(ax2)
lines!(ax1, Temp_rich, sta_1, color =( "#376298", 0.9), linewidth = 5, label = "")
ylims!(ax1, 0, 1.25) # full 0-1 scale (nearly all communities are stable), room for the legend
lines!(ax2, Temp_rich, αij_d_1, color = ("#F8BA17",0.8), linewidth = 5, label = "")
band!(ax2, Temp_rich, αij_d_1 .- αij_d_err_1 , αij_d_1.+ αij_d_err_1, color = ("#F8BA17", 0.3))
linkxaxes!(ax1,ax2)
l1 = [LineElement(color = ("#F8BA17", 0.8), linestyle = nothing, linewidth = 5)]
l2 = [LineElement(color = ("#376298", 0.9), linestyle = nothing, linewidth = 5)]
Legend(f5[1,1], [l1, l2], tellheight = false, tellwidth = false, [ L"\overline{α_{j≠i}/α_{ii}} ", "p(Stability)"], halign = :left, valign = :top, framevisible = false)
Label(f5[1,1, TopLeft()], "(a)")

# (b) stable richness and Chesson's relative limitation ratio
ax3 = Axis(f5[1,2], xlabel = "Temperature (°C)", ylabel = "Richness", xlabelsize = 45, ylabelsize = 45, ygridvisible = true, xgridvisible = true)
ax4 = Axis(f5[1,2], ylabel = "Mean Relative Limitation\nRatio (survivors)", yaxisposition = :right, yticklabelalign = (:left, :center), xlabelsize = 45, ylabelsize = 45, ygridvisible = false, xgridvisible = false, xticklabelsvisible = false, xlabelvisible = false)
hidespines!(ax4)
lines!(ax3, Temp_rich, rich_sta_ρ1, color =( "#015845", 0.9), linewidth = 5, label = "")
band!(ax3, Temp_rich, rich_sta_ρ1 .- rich_sta_err_ρ1 , rich_sta_ρ1.+ rich_sta_err_ρ1, color = ("#015845", 0.3))
band!(ax4, Temp_rich, αij_chesson_d_1 .- αij_chesson_d_err_1 , αij_chesson_d_1.+ αij_chesson_d_err_1, color = ("#8273AC", 0.3))
lines!(ax4, Temp_rich, αij_chesson_d_1, color = ("#8273AC",0.8), linewidth = 5, label = "")
linkxaxes!(ax3,ax4)
ylims!(ax3, nothing, rich_top) # headroom so the legend clears the richness peak
l3 = [LineElement(color = ("#8273AC", 0.8), linestyle = nothing, linewidth = 5)]
l4 = [LineElement(color = ("#015845", 0.9), linestyle = nothing, linewidth = 5)]
Legend(f5[1,2], [l3, l4], tellheight = false, tellwidth = false, [ L"\overline{(α_{ij}/r_i)/(α_{jj}/r_j)}", "Richness (stable)"], halign = :center, valign = :top, framevisible = false)
Label(f5[1,2, TopLeft()], "(b)")
colgap!(f5.layout, 60)
f5
save_fig("temp_vs_stability_and_limitation_ratio_$(SET)", f5)


##################################################
# corrected interactions (Eff_LV_p_opt.jl fixed): stability and diagonal dominance among survivors
# data: ../data/<SET>/summary_stability_survivors.jld2 from analysis/process_div_sta.jl (one value per community)
@load check_file(survivors_file(SET)) all_rich_collect_1 all_leading_collect_1 dsur_collect_1 rowdom_collect_1 relres_collect_1
mask_per_com!(bad_α, all_rich_collect_1, all_leading_collect_1, dsur_collect_1, rowdom_collect_1, relres_collect_1)   # same communities as above
mse(v) = (v = filter(isfinite, v); (mean(v), std(v)/sqrt(length(v))))
stat(x) = (m = [mse(x[t]) for t in 1:num_temps]; (first.(m), last.(m)))
rich_s, rich_s_err = stat(all_rich_collect_1)
res_s, res_s_err = stat([-real.(all_leading_collect_1[t]) for t in 1:num_temps])   # -Re(λmax)
dsur_s, dsur_s_err = stat(dsur_collect_1)
rowdom_s, rowdom_s_err = stat(rowdom_collect_1)
relres_s, relres_s_err = stat(relres_collect_1)
println("unstable communities (Re(λmax) ≥ 0) per temperature: ", [sum(real.(all_leading_collect_1[t]) .>= 0) for t in 1:num_temps])

function line_band!(ax, y, e, col)
    band!(ax, Temp_rich, y .- e, y .+ e, color = (col, 0.3))
    lines!(ax, Temp_rich, y, color = (col, 0.9), linewidth = 5)
end
# f6 = Figure(fontsize = 35, size = (2400, 1500));
# ax = Axis(f6[1,1], ylabel = "Richness", ylabelsize = 40); line_band!(ax, rich_s, rich_s_err, "#015845"); Label(f6[1,1, TopLeft()], "(a)")
# ax = Axis(f6[1,2], ylabel = L"-\mathrm{Re}(λ_{max})", ylabelsize = 40); line_band!(ax, res_s, res_s_err, "#376298"); Label(f6[1,2, TopLeft()], "(b)")
# ax = Axis(f6[1,3], ylabel = L"\text{Relative resilience } \mathrm{Re}(λ_{max})/\max_i J_{ii}", ylabelsize = 34); line_band!(ax, relres_s, relres_s_err, "#8273AC"); Label(f6[1,3, TopLeft()], "(c)")
# ax = Axis(f6[2,1], ylabel = L"\overline{α_{ij}/α_{ii}} \text{ (survivors)}", ylabelsize = 40); line_band!(ax, dsur_s, dsur_s_err, "#F8BA17"); Label(f6[2,1, TopLeft()], "(d)")
# ax = Axis(f6[2,2], ylabel = L"\sum_{j} |α_{ij}/α_{ii}| \text{ (survivors)}", ylabelsize = 40); line_band!(ax, rowdom_s, rowdom_s_err, "#FA8328"); Label(f6[2,2, TopLeft()], "(e)")
# # (f) relative resilience at fixed richness: separates the richness effect from temperature
# ax = Axis(f6[2,3], ylabel = "Relative resilience", ylabelsize = 40); Label(f6[2,3, TopLeft()], "(f)")
# for (S, col) in zip(12:2:18, ["#376298", "#8C9C7A", "#F5D44B", "#9A2B1A"])
#     m = [(v = relres_collect_1[t][all_rich_collect_1[t] .== S]; v = filter(isfinite, v); length(v) >= 10 ? mean(v) : NaN) for t in 1:num_temps]
#     lines!(ax, Temp_rich, m, color = (col, 0.9), linewidth = 4, label = "S = $(S)")
# end
# ylims!(ax, nothing, 0.6) # room for the legend above the lines
# axislegend(ax, position = :ct, orientation = :horizontal, framevisible = false)
# Box(f6[3, 1:3], height = 3, color = :black, strokevisible = false)
# Label(f6[4, 1:3], "Temperature (°C)", fontsize = 50)
# rowgap!(f6.layout, 2, 30); rowgap!(f6.layout, 3, 10)
# f6
# save_fig("stability_dominance_survivors_$(SET)", f6)   # f6 is commented out above

##################################################
# richness, per-interaction ratio and row-sum diagonal dominance among survivors (mean ± SE across communities) and leading eigenvalue, 2 × 2
f7 = Figure(fontsize = 35, size = (1900, 1500));
ax = Axis(f7[1,1], ylabel = "Richness", ylabelsize = 40)
line_band!(ax, rich_s, rich_s_err, "#015845"); Label(f7[1,1, TopLeft()], "(a)")
ax = Axis(f7[1,2], ylabel = L"\overline{α_{ij}/α_{ii}} \text{ (survivors)}", ylabelsize = 40)
line_band!(ax, dsur_s, dsur_s_err, "#F8BA17"); Label(f7[1,2, TopLeft()], "(b)")
ax = Axis(f7[2,1], ylabel = L"\sum_{j} |α_{ij}/α_{ii}| \text{ (survivors)}", ylabelsize = 40)
line_band!(ax, rowdom_s, rowdom_s_err, "#FA8328"); Label(f7[2,1, TopLeft()], "(c)")
## (d) Re(λmax) across communities (stable communities only): Re(λmax) is roughly log-normal in -Re(λmax),
## so the centre is the geometric mean, -exp(mean(ln(-Re λmax))), and the band is × / ÷ one geometric SD, exp(SD(ln(-Re λmax)))
λ_t = [(v = real.(all_leading_collect_1[t]); v[isfinite.(v) .& (v .< 0)]) for t in 1:num_temps]
gm  = [exp(mean(log.(-λ_t[t]))) for t in 1:num_temps]
gsd = [exp(std(log.(-λ_t[t]))) for t in 1:num_temps]
ax = Axis(f7[2,2], ylabel = L"\mathrm{Re}(λ_{max})", ylabelsize = 40)
band!(ax, Temp_rich, -gm .* gsd, -gm ./ gsd, color = ("#376298", 0.3), label = "geometric SD")
lines!(ax, Temp_rich, -gm, color = ("#376298", 0.9), linewidth = 5, label = "geometric mean")
axislegend(ax, position = :lb, framevisible = false)
Label(f7[2,2, TopLeft()], "(d)")
Box(f7[3, 1:2], height = 3, color = :black, strokevisible = false)
Label(f7[4, 1:2], "Temperature (°C)", fontsize = 50)
colgap!(f7.layout, 60); rowgap!(f7.layout, 2, 30); rowgap!(f7.layout, 3, 10)
f7
save_fig("dominance_survivors_$(SET)", f7)



##################################################
# diversity of survivors (SI): Shannon H = -Σ p ln p and Simpson 1 - Σ p² (as vegan::diversity(index = "simpson")), p = relative biomass, mean ± SE across communities
@load check_file(survivors_file(SET)) shannon_collect_1 simpson_collect_1
mask_per_com!(bad_α, shannon_collect_1, simpson_collect_1)
sh, sh_e = mean_se_T(shannon_collect_1); si, si_e = mean_se_T([1 .- 1 ./ v for v in simpson_collect_1])   # stored value is 1/Σp²
## one panel: richness (left axis), Shannon and Simpson diversity on two separate right-hand axes (overlay_axis! from f3 above)
f8 = Figure(fontsize = 35, size = (1500, 850));
g8 = f8[1,1] = GridLayout()
ax = Axis(g8[1,1], xlabel = "Temperature (°C)", ylabel = "Richness", xlabelsize = 45, ylabelsize = 45)
band!(ax, Temp_rich, rich_sta_ρ1 .- rich_sta_err_ρ1, rich_sta_ρ1 .+ rich_sta_err_ρ1, color = ("#015845", 0.3))
lines!(ax, Temp_rich, rich_sta_ρ1, color = ("#015845", 0.9), linewidth = 5)
ylims!(ax, padlims(rich_sta_ρ1, rich_sta_err_ρ1))
div_series = [(sh, sh_e, "#376298", "Shannon Diversity"), (si, si_e, "#C25E8B", "Simpson Diversity")]
for (k, (y, e, col, lab)) in enumerate(div_series)
    ax_d = overlay_axis!(g8, ax, k + 1, padlims(y, e), lab)
    band!(ax_d, Temp_rich, y .- e, y .+ e, color = (col, 0.3)); lines!(ax_d, Temp_rich, y, color = (col, 0.9), linewidth = 5)
end
colgap!(g8, 1, 10); colgap!(g8, 2, 25)
Legend(g8[1,1], [LineElement(color = (c, 0.9), linewidth = 5) for c in ["#015845", "#376298", "#C25E8B"]], ["Richness", "Shannon Diversity", "Simpson Diversity"],
       tellheight = false, tellwidth = false, halign = :center, valign = :top, orientation = :horizontal, framevisible = false, labelsize = 30)
f8
save_fig("diversity_$(SET)", f8)


##################################################
# temp_vs_richness_and_stability_stable: (a) row-sum diagonal dominance Σj |αij/αii| among survivors, inset: mean αij/αii among survivors;
# (b) richness and Chesson's relative limitation ratio (survivors), inset: ratio against richness with the correlation (as rich_chesson_<SET>)
f9 = Figure(fontsize = 35, size = (2500, 950));
## (a)
lims_pad(y, e, top) = (hi = maximum(filter(isfinite, y .+ e)); lo = minimum(filter(isfinite, y .- e)); (lo - 0.05*(hi - lo), hi + top*(hi - lo)))
ax = Axis(f9[1,1], xlabel = "Temperature (°C)", ylabel = L"\sum_{j} |α_{ij}/α_{ii}| \text{ (survivors)}", xlabelsize = 45, ylabelsize = 40)
line_band!(ax, rowdom_s, rowdom_s_err, "#FA8328"); ylims!(ax, lims_pad(rowdom_s, rowdom_s_err, 0.15))
## inset: probability of stability (fraction of communities with Re λmax < 0 of the survivors' ELV Jacobian; dropped and failed runs not counted)
sta_s = [(l = filter(isfinite, real.(all_leading_collect_1[t])); sum(l .< 0) / length(l)) for t in 1:num_temps]
ins = Axis(f9[1,1], width = Relative(0.24), height = Relative(0.26), halign = 0.5, valign = 0.96, backgroundcolor = :white,   # same size as the inset in (b)
           xlabel = "Temperature (°C)", ylabel = "P(stable)", xlabelsize = 24, ylabelsize = 24, xticklabelsize = 18, yticklabelsize = 18,
           xgridvisible = false, ygridvisible = false, yticks = 0:0.5:1)
lines!(ins, Temp_rich, sta_s, color = ("#376298", 0.9), linewidth = 3)
ylims!(ins, -0.05, 1.1)
println("probability of stability (survivors) range: ", extrema(sta_s))
Label(f9[1,1, TopLeft()], "(a)")
## (b) mean relative limitation ratio (αij/ri)/(αjj/rj) over surviving pairs. The summed version Σ_{j≠i} (Chesson 2018, ineq. 37) grows with
##     richness (S - 1 terms; r = +0.99 with richness), so it is not used here (see αij_chesson_d_1 / f3s for that version)
col_r = "#015845"; col_c = "#8273AC"
ax1 = Axis(f9[1,2], xlabel = "Temperature (°C)", ylabel = "Richness", xlabelsize = 45, ylabelsize = 45)
ax2 = Axis(f9[1,2], ylabel = "Relative Limitation Ratio", yaxisposition = :right, ylabelsize = 40,
           xticklabelsvisible = false, xlabelvisible = false, ygridvisible = false, xgridvisible = false)
hidespines!(ax2); linkxaxes!(ax1, ax2)
band!(ax1, Temp_rich, rich_sta_ρ1 .- rich_sta_err_ρ1, rich_sta_ρ1 .+ rich_sta_err_ρ1, color = (col_r, 0.3)); lines!(ax1, Temp_rich, rich_sta_ρ1, color = (col_r, 0.9), linewidth = 5)
band!(ax2, Temp_rich, αij_chesson_d_1 .- αij_chesson_d_err_1, αij_chesson_d_1 .+ αij_chesson_d_err_1, color = (col_c, 0.3)); lines!(ax2, Temp_rich, αij_chesson_d_1, color = (col_c, 0.9), linewidth = 5)
ylims!(ax1, lims_pad(rich_sta_ρ1, rich_sta_err_ρ1, 0.45)); ylims!(ax2, lims_pad(αij_chesson_d_1, αij_chesson_d_err_1, 0.45))
Legend(f9[1,2], [LineElement(color = (col_r, 0.9), linewidth = 5), LineElement(color = (col_c, 0.9), linewidth = 5)],
       ["Richness", L"\overline{(α_{ij}/r_i)/(α_{jj}/r_j)} \text{ (survivors)}"],
       tellheight = false, tellwidth = false, halign = :left, valign = :top, margin = (20, 20, 15, 15), rowgap = 14, framevisible = false, labelsize = 30)
okc = isfinite.(rich_sta_ρ1) .& isfinite.(αij_chesson_d_1)
corr_rc = cor(rich_sta_ρ1[okc], αij_chesson_d_1[okc])
ins2 = Axis(f9[1,2], width = Relative(0.24), height = Relative(0.26), halign = 0.97, valign = 0.96, backgroundcolor = :white,
            xlabel = "Richness", ylabel = "Ratio", xlabelsize = 24, ylabelsize = 24, xticklabelsize = 18, yticklabelsize = 18, xgridvisible = false, ygridvisible = false)
errorbars!(ins2, rich_sta_ρ1, αij_chesson_d_1, αij_chesson_d_err_1, color = (col_c, 0.8), whiskerwidth = 5, linewidth = 1.5)
errorbars!(ins2, rich_sta_ρ1, αij_chesson_d_1, rich_sta_err_ρ1, direction = :x, color = (col_c, 0.8), whiskerwidth = 5, linewidth = 1.5)
scatter!(ins2, rich_sta_ρ1, αij_chesson_d_1, color = (col_c, 0.9), markersize = 9)
text!(ins2, 0.95, 0.93, text = "corr = $(round(corr_rc, digits = 2))", space = :relative, align = (:right, :top), fontsize = 20)
Label(f9[1,2, TopLeft()], "(b)")
colgap!(f9.layout, 80)
f9
save_fig("temp_vs_richness_and_stability_stable_$(SET)", f9)

