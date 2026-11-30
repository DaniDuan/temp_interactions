## Four interaction panels against temperature, shared by fig_SI_leakage.jl (leakage levels) and fig_SI_leakage_slope.jl
## (leakage fraction rising / falling with temperature):
##   (a) mean αii, (b) mean αj≠i: pooled over species (pairs) and communities, ± SE (as before)
##   (c) % of αij > 0 (facilitative): per-community percentage, mean ± SE across communities (pairs of a community are not independent)
##   (d) mean αij/αii over all pairs with |αij/αii| ≤ 100, pooled ± SE (as the inter-intraspecific ratio in fig_main_richness.jl)
## Inputs are the pooled vectors of summary_stability_rho_chesson.jld2 (all_ii_collect_1, all_ij_collect_1, dℵij_collect_1), already masked
## with mask_bad_α! / add_unsettled! (common.jl); rows = the communities to use (block c of N or N(N-1) values is community c).
blocks(x, rows, n) = isempty(rows) ? Float64[] : vcat([view(x, (c-1)*n+1:c*n) for c in rows]...)
function leak_curves(ii, ij, dij, rows)
    n_off = N*(N-1); nt = length(ii)
    ratio_se(v) = (v = filter(y -> isfinite(y) && -100 <= y <= 100, v); (mean(v), std(v)/sqrt(length(v))))
    function pct_pos(t)
        fr = [(v = filter(isfinite, view(ij[t], (c-1)*n_off+1:c*n_off)); isempty(v) ? NaN : 100mean(v .> 0)) for c in rows]
        return mean_se(fr)
    end
    sp(y) = (first.(y), last.(y))
    return (ii = sp([mean_se(blocks(ii[t], rows, N)) for t in 1:nt]),
            ij = sp([mean_se(blocks(ij[t], rows, n_off)) for t in 1:nt]),
            pos = sp([pct_pos(t) for t in 1:nt]),
            ratio = sp([ratio_se(blocks(dij[t], rows, n_off)) for t in 1:nt]))
end
leak_ylabels = (ii = L"α_{ii}", ij = L"α_{j≠i}", pos = L"\%\ α_{ij} > 0\ \mathrm{(facilitative)}", ratio = L"\overline{α_{ij}/α_{ii}}")
## 2 x 2 axes in grid position g (a GridLayout or figure position); returns the axes in the order (a)-(d)
function leak_axes(g)
    axs = Axis[]
    for (k, key) in enumerate((:ii, :ij, :pos, :ratio))
        ax = Axis(g[(k-1) ÷ 2 + 1, (k-1) % 2 + 1], xlabel = "Temperature (°C)", ylabel = leak_ylabels[key], ylabelsize = 45,
                  ygridvisible = false, xgridvisible = false)
        Label(g[(k-1) ÷ 2 + 1, (k-1) % 2 + 1, TopLeft()], "($('a' + k - 1))", font = :bold, padding = (0, 10, 10, 0))
        push!(axs, ax)
    end
    return axs
end
function leak_lines!(axs, cv, color; label = nothing, linestyle = :solid)
    for (ax, key) in zip(axs, (:ii, :ij, :pos, :ratio))
        m, e = cv[key]
        ok = isfinite.(m) .& isfinite.(e)
        band!(ax, Temp_rich[ok], (m .- e)[ok], (m .+ e)[ok], color = (color, 0.25))
        lines!(ax, Temp_rich[ok], m[ok], color = color, linewidth = 3, linestyle = linestyle, label = label)
    end
end
