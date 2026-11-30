include(joinpath(@__DIR__, "common.jl")); using Printf

## SI: sensitivity of the community results to the trait means, on a 3 x 3 grid (run sets in cluster/run_sets.jl):
##   GRID = "um" (default): mean log u₀ and log m₀ at Tr = 10 °C (sets um_*; the centre, -0.81 and -1.50, is the main set);
##                          empirical means -0.81 / -1.50 and medians -0.70 / -1.38 (Smith et al. 2020)
##   GRID = "E":            mean activation energies E_u and E_m (sets E_*); empirical means 0.81 / 0.57 and medians 0.78 / 0.59
##                          (Smith et al. 2019); none of the nine is the main set, so main is drawn as a black reference line
##   GRID = "B0":           mean log u₀ and log m₀ on a round grid, step 0.15 (sets B0_*), covering the empirical means and medians;
##                          main drawn as a black reference line
## Data: ../data/<set>/summary_stability_survivors.jld2 (per-community values, from process_div_sta.jl)
## (a) richness, (b) fraction of stable communities, (c) mean αj≠i/αii, (d) Var(log|αj≠i|), (e) mean αii, (f) mean αj≠i
@isdefined(GRID) || (GRID = "um")
grids = Dict(
    "E"  => (a_vals = [("Eu070", 0.70), ("Eu080", 0.80), ("Eu090", 0.90)], b_vals = [("Em050", 0.50), ("Em060", 0.60), ("Em070", 0.70)],
             set_of = (na, nb) -> "E_$(na)_$(nb)", reference = "main",
             a_lab = v -> @sprintf("E_u = %.2f eV", v), b_lab = v -> @sprintf("E_m = %.2f eV", v),
             a_title = "Uptake (mean 0.81, median 0.78)", b_title = "Respiration (mean 0.57, median 0.59)",
             ref_lab = "main (E_u = 0.81, E_m = 0.57)", out = "trait_E_sensitivity"),
    "B0" => (a_vals = [("u095", -0.95), ("u080", -0.80), ("u065", -0.65)], b_vals = [("m165", -1.65), ("m150", -1.50), ("m135", -1.35)],
             set_of = (na, nb) -> "B0_$(na)_$(nb)", reference = "main",
             a_lab = v -> @sprintf("log u₀ = %.2f", v), b_lab = v -> @sprintf("log m₀ = %.2f", v),
             a_title = "Uptake (mean -0.81, median -0.70)", b_title = "Respiration (mean -1.50, median -1.38)",
             ref_lab = "main (log u₀ = -0.81, log m₀ = -1.50)", out = "trait_B0_sensitivity"),
    "um" => (a_vals = [("u092", -0.92), ("u081", -0.81), ("u070", -0.70)], b_vals = [("m162", -1.62), ("m150", -1.50), ("m138", -1.38)],
             set_of = (na, nb) -> (na, nb) == ("u081", "m150") ? "main" : "um_$(na)_$(nb)", reference = nothing,
             a_lab = v -> @sprintf("log u₀ = %.2f", v) * (v == -0.70 ? " (median)" : v == -0.81 ? " (mean)" : ""),
             b_lab = v -> @sprintf("log m₀ = %.2f", v) * (v == -1.38 ? " (median)" : v == -1.50 ? " (mean)" : ""),
             a_title = "Uptake", b_title = "Respiration", ref_lab = "", out = "trait_means_sensitivity"))
haskey(grids, GRID) || error("GRID must be one of $(join(keys(grids), ", "))")
grid = grids[GRID]
α_names = (:mii_collect_1, :mij_collect_1, :mratio_collect_1, :varlogij_collect_1, :maxabsα_collect_1)

## per-community α summaries from the large file, for a survivors file processed before these were added
function α_from_big(set)
    println("$(set): survivors file has no α means; computing them from the large summary file (slow)")
    d = load_vars(check_file(summary_file(set)), :all_ii_collect_1, :all_ij_collect_1, :dℵij_collect_1)
    mask_bad_α!(d.all_ii_collect_1, d.all_ij_collect_1, d.dℵij_collect_1)   # |α| > α_MAX (common.jl)
    n_com = length(d.all_ii_collect_1[1]) ÷ N; n_off = N*(N-1)
    blk(v, c, n) = v[(c-1)*n+1:c*n]
    mii = [[mean(blk(d.all_ii_collect_1[t], c, N)) for c in 1:n_com] for t in 1:num_temps]
    mij = [[mean(blk(d.all_ij_collect_1[t], c, n_off)) for c in 1:n_com] for t in 1:num_temps]
    mratio = [[(v = filter(x -> isfinite(x) && -100 <= x <= 100, blk(d.dℵij_collect_1[t], c, n_off)); isempty(v) ? NaN : mean(v)) for c in 1:n_com] for t in 1:num_temps]
    varlog = [[var(log.(abs.(blk(d.all_ij_collect_1[t], c, n_off)))) for c in 1:n_com] for t in 1:num_temps]
    return (mii_collect_1 = mii, mij_collect_1 = mij, mratio_collect_1 = mratio, varlogij_collect_1 = varlog)
end

function um_data(set)
    file = check_file(survivors_file(set))
    d = load_vars(file, :all_rich_collect_1, :all_leading_collect_1)
    has_α = jldopen(f -> all(haskey(f, String(n)) for n in α_names), file)
    a = has_α ? load_vars(file, α_names...) : α_from_big(set)
    if has_α   # per-community maximum |α| (process_div_sta.jl): drop communities with |α| > α_MAX, as in common.jl
        mx = a.maxabsα_collect_1
        bad = [mx[t] .> α_MAX for t in 1:num_temps]; mask_per_com!(bad, values(a)...)
        sum(sum, bad) > 0 && println("$(set): dropped $(sum(sum, bad)) community × temperature case(s) with |α| > $(α_MAX)")
    end
    uns = unsettled_communities(set)   # never reached equilibrium (common.jl): dropped from every measure
    mask_per_com!(uns, d.all_rich_collect_1, d.all_leading_collect_1, values(a)...)
    stable = [(v = real.(d.all_leading_collect_1[t]); v = v[isfinite.(v)]; mean(v .< 0)) for t in 1:num_temps]
    return (rich = mean_se_T(d.all_rich_collect_1), stable = stable, ratio = mean_se_T(a.mratio_collect_1),
            varlog = mean_se_T(a.varlogij_collect_1), mii = mean_se_T(a.mii_collect_1), mij = mean_se_T(a.mij_collect_1))
end

load_or_skip(s) = try um_data(s) catch e; println("skipping $(s): ", sprint(showerror, e)[1:min(200, end)]); nothing end
D = Dict{Tuple{String,String}, Any}()
for (na, _) in grid.a_vals, (nb, _) in grid.b_vals
    x = load_or_skip(grid.set_of(na, nb)); x === nothing || (D[(na, nb)] = x)
end
isempty(D) && error("no data for GRID = \"$(GRID)\" downloaded yet")
ref = grid.reference === nothing ? nothing : load_or_skip(grid.reference)

a_cols = Dict(zip(first.(grid.a_vals), ["#0758AE", "#8C6BB1", "#FA8328"]))
b_styles = Dict(zip(first.(grid.b_vals), [:dot, :solid, :dash]))
is_main(na, nb) = grid.set_of(na, nb) == "main"

f = Figure(fontsize = 28, size = (1950, 1200));
panels = [(:rich, "Richness", true), (:stable, "Fraction stable", false), (:ratio, L"\overline{α_{j≠i}/α_{ii}}", true),
          (:varlog, L"Var(\log|α_{j≠i}|)", true), (:mii, L"\bar{α}_{ii}", true), (:mij, L"\bar{α}_{j≠i}", true)]
for (k, (key, ylab, has_se)) in enumerate(panels)
    r, c = fldmod1(k, 3)
    ax = Axis(f[r, c], xlabel = r == 2 ? "Temperature (°C)" : "", ylabel = ylab, ygridvisible = false, xgridvisible = false)
    for (na, _) in grid.a_vals, (nb, _) in grid.b_vals
        haskey(D, (na, nb)) || continue
        x = getproperty(D[(na, nb)], key); y = has_se ? x[1] : x
        has_se && band!(ax, Temp_rich, y .- x[2], y .+ x[2], color = (a_cols[na], 0.15))
        lines!(ax, Temp_rich, y, color = (a_cols[na], 0.9), linestyle = b_styles[nb], linewidth = is_main(na, nb) ? 5 : 3)
    end
    if ref !== nothing
        x = getproperty(ref, key); lines!(ax, Temp_rich, has_se ? x[1] : x, color = (:black, 0.9), linewidth = 4)
    end
    key == :stable && ylims!(ax, 0, 1.05)   # a fraction; all communities are stable, so the line sits at 1
    Label(f[r, c, TopLeft()], "($('a' + k - 1))")
end
leg_el = Vector{Vector{LineElement}}([[LineElement(color = a_cols[na], linewidth = 4) for (na, _) in grid.a_vals], [LineElement(color = :gray30, linestyle = b_styles[nb], linewidth = 3) for (nb, _) in grid.b_vals]])
leg_lb = Vector{Vector{String}}([[grid.a_lab(v) for (_, v) in grid.a_vals], [grid.b_lab(v) for (_, v) in grid.b_vals]])
leg_tt = String[grid.a_title, grid.b_title]
if ref !== nothing
    push!(leg_el, [LineElement(color = :black, linewidth = 4)]); push!(leg_lb, [grid.ref_lab]); push!(leg_tt, "Reference")
end
Legend(f[1:2, 4], leg_el, leg_lb, leg_tt, framevisible = false)
f
save_fig(grid.out, f)

amax(v) = argmax(replace(v, NaN => -Inf)); amin(v) = argmin(replace(v, NaN => Inf))   # skip temperatures where every community failed
println("\nset                 peak richness (T)    T of min αj≠i/αii   T of min Var(log|αj≠i|)")
rows = [(grid.set_of(na, nb), D[(na, nb)]) for (na, _) in grid.a_vals, (nb, _) in grid.b_vals if haskey(D, (na, nb))]
ref === nothing || push!(rows, ("main (reference)", ref))
for (s, d) in rows
    println(rpad(s, 20), rpad("$(round(d.rich[1][amax(d.rich[1])], digits = 1)) ($(Temp_rich[amax(d.rich[1])]) °C)", 21),
            rpad("$(Temp_rich[amin(d.ratio[1])]) °C", 20), "$(Temp_rich[amin(d.varlog[1])]) °C")
end
