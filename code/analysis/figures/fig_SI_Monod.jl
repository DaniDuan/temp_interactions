## SI Monod test: data ../data/Eff_Ks_modular/summary_test_Ks.jld2 from analysis/process_test_Ks.jl
include(joinpath(@__DIR__, "common.jl"))
Ks_file = "../data/Eff_Ks_modular/summary_test_Ks.jld2"

## Supplementary test: Monod uptake with different Ks (cluster/sim_Harvey_eff_Ks.jl)
## data collected on the cluster by analysis/process_test_Ks.jl (see there for the layout)
@load check_file(Ks_file) input_names Ks_values rep_ids all_ii_collect ij_n ij_mean ij_var ij_min ij_max
## fraction of negative αij and medians (added later; older summary files do not have them)
has_neg = jldopen(file -> haskey(file, "ij_neg"), check_file(Ks_file), "r")
has_neg && @load check_file(Ks_file) ij_neg ij_med
input_titles = ["Constant", "Leaching", "Chemostat"]
Ks_labels = [Ks isa Number ? "Ks = $(Ks)" : "Linear" for Ks in Ks_values] # "linear" = linear-uptake baseline from the same simulations
n_in = length(input_names); n_Ks = length(Ks_values)
num_temps = 31
Temp_rich = range(0, num_temps-1, length = num_temps)

############## means ##############
## αii: mean and SE over all finite values pooled across replicates, ignoring unrealistic values (|α| > α_cut)
α_cut = 1
mean_se(v) = (v = filter(x -> isfinite(x) && abs(x) <= α_cut, v); isempty(v) ? (NaN, NaN) : (mean(v), std(v)/sqrt(length(v))))
## αij: the same pooled mean and SE, rebuilt from per-run counts, means and variances (|α| > α_cut already removed in process_test_Ks.jl)
function pooled_mean_se(n, m, v)
    keep = n .> 0
    n, m, v = n[keep], m[keep], v[keep]
    N_tot = sum(n)
    N_tot < 2 && return (NaN, NaN)
    μ = sum(n .* m) / N_tot
    σ² = (sum((n .- 1) .* v) + sum(n .* (m .- μ).^2)) / (N_tot - 1)
    return (μ, sqrt(σ² / N_tot))
end

mean_ii = zeros(n_in, n_Ks, num_temps); mean_iierr = zeros(n_in, n_Ks, num_temps)
mean_ij = zeros(n_in, n_Ks, num_temps); mean_ijerr = zeros(n_in, n_Ks, num_temps)
n_kept = zeros(Int, n_in, n_Ks, num_temps)
for ρ in 1:n_in, k in 1:n_Ks, t in 1:num_temps
    n_kept[ρ, k, t] = sum(ij_n[ρ][k][:, t] .> 0)
    mean_ii[ρ, k, t], mean_iierr[ρ, k, t] = mean_se(reduce(vcat, all_ii_collect[ρ][k][t], init = Float64[]))
    mean_ij[ρ, k, t], mean_ijerr[ρ, k, t] = pooled_mean_se(ij_n[ρ][k][:, t], ij_mean[ρ][k][:, t], ij_var[ρ][k][:, t])
end
for ρ in 1:n_in, k in 1:n_Ks
    println(rpad("$(input_titles[ρ]), $(Ks_labels[k])", 22), ": replicates = ", length(rep_ids[ρ][k]), ", runs kept per temperature = ", n_kept[ρ, k, :])
end


############## diagnosing one temperature ##############
T_check = 27 # °C
ρ_check = 1  # 1 constant, 2 leaching, 3 chemostat
t = T_check + 1
for k in 1:n_Ks
    println("\n$(input_titles[ρ_check]), $(Ks_labels[k]) at $(T_check) °C: rep, mean αii, mean αij, min αij, max αij")
    for r in eachindex(rep_ids[ρ_check][k])
        if ij_n[ρ_check][k][r, t] == 0
            println("  rep $(rep_ids[ρ_check][k][r]): failed")
            continue
        end
        println("  rep $(rep_ids[ρ_check][k][r]): ", round(mean_se(all_ii_collect[ρ_check][k][t][r])[1], sigdigits=3), ", ",
            round(ij_mean[ρ_check][k][r, t], sigdigits=3), ", ", round(ij_min[ρ_check][k][r, t], sigdigits=3), ", ", round(ij_max[ρ_check][k][r, t], sigdigits=3))
    end
end

############## plotting ##############
## Ks values shown, followed by linear uptake (if in the summary)
k_plot = vcat(findall(Ks -> Ks isa Number && Ks in [0.1, 0.5, 1.0, 2.0], Ks_values), findall(==("linear"), Ks_values))
plot_labels = Ks_labels[k_plot]
cscheme = ColorScheme(range(colorant"#376298",colorant"#F5D44B", length = 3))
cscheme1 = ColorScheme(range(colorant"#F5D44B",colorant"#9A2B1A", length = 2))
cs = vcat(cscheme[1:3], cscheme1[2:2], colorant"black") # one colour per Ks, low to high, then linear (black)

function plot_Ks!(ax, y, yerr)
    yerr = replace(yerr, NaN => 0.0) # no band where SE is undefined
    for k in axes(y, 1)
        lines!(ax, Temp_rich, y[k,:], color = (cs[k], 0.9), linewidth = 4, label = plot_labels[k])
        band!(ax, Temp_rich, y[k,:] .- yerr[k,:], y[k,:] .+ yerr[k,:], color = (cs[k], 0.2))
    end
end

panel = ["(a)" "(b)" "(c)"; "(d)" "(e)" "(f)"]
f = Figure(fontsize = 35, size = (2400, 1500));
for ρ in 1:n_in
    # y labels only on the left column
    ax1 = Axis(f[1,ρ], title = input_titles[ρ], ylabel = ρ == 1 ? L"α_{ii}" : "", ylabelsize = 50)
    plot_Ks!(ax1, mean_ii[ρ,k_plot,:], mean_iierr[ρ,k_plot,:])
    Label(f[1,ρ, TopLeft()], panel[1,ρ])
    ax2 = Axis(f[2,ρ], ylabel = ρ == 1 ? L"α_{i≠j}" : "", ylabelsize = 50)
    plot_Ks!(ax2, mean_ij[ρ,k_plot,:], mean_ijerr[ρ,k_plot,:])
    Label(f[2,ρ, TopLeft()], panel[2,ρ])
    ρ == 1 && Legend(f[1:2, n_in+1], ax1, "Half-saturation \nconstant", framevisible = false)
end
# one shared x label for all columns, with a horizontal line above it
Box(f[3, 1:n_in], height = 3, color = :black, strokevisible = false)
Label(f[4, 1:n_in], "Temperature (°C)", fontsize = 50)
rowgap!(f.layout, 2, 30); rowgap!(f.layout, 3, 10)
f
save_fig("α_Monod", f)

############## fraction of negative αij ##############
## pooled fraction over all pairs, band = SE across communities (pairs within a community are not independent)
if has_neg
    frac_neg = fill(NaN, n_in, n_Ks, num_temps); frac_negerr = fill(NaN, n_in, n_Ks, num_temps)
    med_ij = fill(NaN, n_in, n_Ks, num_temps)
    for ρ in 1:n_in, k in 1:n_Ks, t in 1:num_temps
        n = ij_n[ρ][k][:, t]; keep = n .> 0
        sum(keep) < 2 && continue
        frac_neg[ρ, k, t] = sum(ij_neg[ρ][k][keep, t]) / sum(n[keep])
        fr = ij_neg[ρ][k][keep, t] ./ n[keep]
        frac_negerr[ρ, k, t] = std(fr) / sqrt(length(fr))
        med_ij[ρ, k, t] = median(ij_med[ρ][k][keep, t]) # median of the per-community medians
    end
    for ρ in 2:n_in
        println("\n$(input_titles[ρ]): fraction of αij < 0 at 0, 10, 15, 20, 25, 30 °C")
        for k in k_plot
            println("  ", rpad(Ks_labels[k], 10), round.(frac_neg[ρ, k, [1, 11, 16, 21, 26, 31]], digits = 2))
        end
    end

    f2 = Figure(fontsize = 35, size = (2400, 800));
    for ρ in 1:n_in
        ax = Axis(f2[1,ρ], title = input_titles[ρ], ylabel = ρ == 1 ? L"\text{Fraction of } α_{i≠j} < 0" : "", ylabelsize = 40, limits = (nothing, (0, 1)))
        hlines!(ax, 0.5, color = :grey, linestyle = :dash, linewidth = 2)
        plot_Ks!(ax, frac_neg[ρ,k_plot,:], frac_negerr[ρ,k_plot,:])
        Label(f2[1,ρ, TopLeft()], panel[1,ρ])
        ρ == 1 && Legend(f2[1, n_in+1], ax, "Half-saturation \nconstant", framevisible = false)
    end
    Box(f2[2, 1:n_in], height = 3, color = :black, strokevisible = false)
    Label(f2[3, 1:n_in], "Temperature (°C)", fontsize = 50)
    rowgap!(f2.layout, 1, 30); rowgap!(f2.layout, 2, 10)
    f2
    save_fig("α_Monod_frac_neg", f2)
else
    println("\nsummary_test_Ks.jld2 has no ij_neg / ij_med yet: rerun analysis/process_test_Ks.jl on the cluster")
end

############## richness and the two ratios (as in fig_main_richness.jl) ##############
## richness over all communities that reached steady state (mean ± SE); αj≠i/αii pooled over all pairs (mean ± SE);
## Chesson's ratio (αij/ri)/(αjj/rj) over surviving pairs, averaged within each community, then mean ± SE across communities.
## Ratios use the raw α (not α_cut), filtered at ±100 as in the main text (analysis/ratio_stats.jl)
has_ratio = jldopen(file -> haskey(file, "ches"), check_file(Ks_file), "r")
has_ratio && !jldopen(file -> haskey(file, "ches_survivors"), Ks_file, "r") &&
    @warn "summary_test_Ks.jld2 was processed before the Chesson ratio was restricted to survivors: rerun process_test_Ks.sh on Harvey and download it again"
function dyn_stats(rich, dn, dsum, dsumsq, ch) # matrices [community, t]
    s = (rich = fill(NaN, num_temps), rich_err = fill(NaN, num_temps),
         d = fill(NaN, num_temps), d_err = fill(NaN, num_temps), ches = fill(NaN, num_temps), ches_err = fill(NaN, num_temps))
    for t in 1:num_temps
        rs = filter(isfinite, rich[:, t])
        isempty(rs) && continue
        s.rich[t] = mean(rs); s.rich_err[t] = std(rs) / sqrt(length(rs))
        n = sum(dn[:, t]); μ = sum(dsum[:, t]) / n
        s.d[t] = μ; s.d_err[t] = sqrt((sum(dsumsq[:, t]) - n * μ^2) / (n - 1) / n)
        c = filter(isfinite, ch[:, t])
        s.ches[t] = mean(c); s.ches_err[t] = std(c) / sqrt(length(c))
    end
    return s
end

if has_ratio
    @load check_file(Ks_file) rich_collect d_n d_sum d_sumsq ches
    dyn = [[dyn_stats(rich_collect[ρ][k], d_n[ρ][k], d_sum[ρ][k], d_sumsq[ρ][k], ches[ρ][k]) for k in 1:n_Ks] for ρ in 1:n_in]
    ## rows: k_plot (Ks values, then linear)
    stack_rows(ρ, f) = reduce(vcat, [permutedims(getfield(dyn[ρ][k], f)) for k in k_plot])

    ## temperatures of maximum richness and minimum ratios
    for ρ in 1:n_in
        println("\n$(input_titles[ρ]): T (°C) of min αj≠i/αii, max richness, min Chesson ratio")
        for (lab, s) in [(Ks_labels[k], dyn[ρ][k]) for k in k_plot]
            Tm(v, f) = all(isnan, v) ? NaN : Temp_rich[f(replace(v, NaN => (f === argmax ? -Inf : Inf)))]
            println("  ", rpad(lab, 10), Tm(s.d, argmin), ", ", Tm(s.rich, argmax), ", ", Tm(s.ches, argmin))
        end
    end

    rows_y = [(:d, :d_err, L"\overline{α_{j≠i}/α_{ii}}"), (:rich, :rich_err, "Richness"),
              (:ches, :ches_err, L"\overline{(α_{ij}/r_i)/(α_{jj}/r_j)} \text{ (survivors)}")]
    n_rows = length(rows_y)
    panel3 = permutedims(reshape(["($(c))" for c in 'a':'i'], n_in, n_rows)) # [row, column], (a)-(c) on the first row
    f3 = Figure(fontsize = 35, size = (2400, 2000));
    for ρ in 1:n_in, (row, (fy, fe, lab)) in enumerate(rows_y)
        ax = Axis(f3[row, ρ], title = row == 1 ? input_titles[ρ] : "", ylabel = ρ == 1 ? lab : "", ylabelsize = 40)
        plot_Ks!(ax, stack_rows(ρ, fy), stack_rows(ρ, fe))
        Label(f3[row, ρ, TopLeft()], panel3[row, ρ])
        ρ == 1 && row == 1 && Legend(f3[1:n_rows, n_in+1], ax, "Half-saturation \nconstant", framevisible = false)
    end
    Box(f3[n_rows+1, 1:n_in], height = 3, color = :black, strokevisible = false)
    Label(f3[n_rows+2, 1:n_in], "Temperature (°C)", fontsize = 50)
    rowgap!(f3.layout, n_rows, 30); rowgap!(f3.layout, n_rows+1, 10)
    f3
    save_fig("rich_ratio_Monod", f3)
else
    println("\nsummary_test_Ks.jld2 has no richness / ratios yet: rerun analysis/process_test_Ks.jl on the cluster")
end
