## SI figures that need only small local simulations (no cluster data), all with modular uptake and leakage:
##  (1) MiCRM vs ELV consumer dynamics at 0 and 30 °C (example community of the main set)
##  (2) trait TPCs (Boltzmann-Arrhenius part) of u and m for minimal (ρ = 0), realistic (ρ = -0.5) and maximal (ρ = -1) trade-off
##  (3) KS test for log-normality of αii and αj≠i without thermal metabolic constraints (normally distributed u and m)
include(joinpath(@__DIR__, "common.jl"))
using HypothesisTests
cond_ss(du, t, integrator) = norm(integrator(t, Val{1})) <= eps()
cb_ss = DiscreteCallback(cond_ss, terminate!)
x0 = vcat(fill(0.1, N), fill(1, M))

########## (1) MiCRM vs ELV dynamics ##########
f = Figure(fontsize = 30, size = (1600, 1300));
for (r, Tc) in enumerate([0, 30])
    p = example_params("main"; T = 273.15 + Tc)
    sol = solve(ODEProblem(dxx!, x0, (0.0, 2.5e10), p), AutoVern7(Rodas5()), callback = cb_ss)
    p_lv = Eff_LV_params(p = p, sol = sol)
    sol_lv = solve(ODEProblem(LV_dx!, fill(0.1, N), (0.0, 2.5e10), p_lv), AutoVern7(Rodas5()), callback = cb_ss)
    ## time axis: up to 3x the time after which every consumer stays within 1% of its final abundance; same range for MiCRM and ELV in a row
    function t_settle(sol)
        C = reduce(hcat, [u[1:N] for u in sol.u]); Cend = C[:, end]; tol = 0.01 * maximum(Cend)
        k = findlast(j -> maximum(abs.(C[:, j] .- Cend)) > tol, 1:size(C, 2))
        return 3 * sol.t[something(k, 1)]
    end
    tmax = max(t_settle(sol), t_settle(sol_lv))
    for (c, (s, lab, col)) in enumerate([(sol, "MiCRM", "#0758AE"), (sol_lv, "ELV", "#4F363E")])
        ax = Axis(f[r, c], xlabel = "Time", ylabel = c == 1 ? "Consumer Abundance" : "", title = "$(lab), $(Tc) °C", ygridvisible = false, xgridvisible = false)
        keep = s.t .<= tmax
        xlims!(ax, 0, tmax)
        t = s.t[keep]; tail = t[end] < tmax   # a run that reached steady state earlier is drawn flat at its final value up to tmax
        for i in 1:N
            y = [u[i] for u in s.u[keep]]
            lines!(ax, tail ? vcat(t, tmax) : t, tail ? vcat(y, s.u[end][i]) : y, color = (col, 0.8), linewidth = 2)
        end
    end
    Label(f[r, 1, TopLeft()], "($('a' + r - 1))")
    println("$(Tc) °C: survivors MiCRM $(sum(sol.u[end][1:N] .> 1e-7)), ELV $(sum(sol_lv.u[end] .> 1e-7)); ",
            "max |C*_MiCRM - C*_ELV| = $(round(maximum(abs.(sol.u[end][1:N] .- sol_lv.u[end])), sigdigits = 3))")
end
f
save_fig("MiCRM_ELV_dynamics", f)

########## (2) trait TPCs under three trade-off levels ##########
k_B = 0.0000862
ΔT(Tc) = -(1 / k_B) * (1 / (Tc + 273.15) - 1 / Tr)
f = Figure(fontsize = 30, size = (1800, 900));
for (c, (s, title)) in enumerate([("rho0", "Minimal Trade-off (ρ = 0)"), ("main", "ρ = -0.5"), ("rho1", "Maximal Trade-off (ρ = -1)")])
    p = example_params(s)
    for (r, (j, lab, col)) in enumerate([(1, "log(u)", "#FA8328"), (2, "log(m)", "#015845")])
        ax = Axis(f[r, c], title = r == 1 ? title : "", xlabel = r == 2 ? "Temperature (°C)" : "", ylabel = c == 1 ? lab : "")
        for i in 1:30   # 30 example species
            lines!(ax, Temp_rich, log(p.B[i, j]) .+ p.E[i, j] .* ΔT.(Temp_rich), color = (col, 0.6), linewidth = 2)
        end
    end
end
f
save_fig("trait_TPC_tradeoffs", f)

########## (3) KS test without thermal metabolic constraints ##########
## u (total uptake) and m drawn from normal distributions with σ = 0.1 around 2.5 and 1 (as the earlier uniform runs), modular structure
n_com = 30
αii_noT = Float64[]; αij_noT = Float64[]
for c in 1:n_com
    Random.seed!(1000 + c)
    u_sum = rand(Normal(2.5, 0.1), N); m = rand(Normal(1.0, 0.1), N); L = draw_L(0.3, N)   # per-species leakage, as in the main runs
    u, _, _ = modular_uptake(N, M; N_modules = 10, s_ratio = 50.0, u_sum = u_sum)
    l = modular_leakage(N, M; n_byproducts = 2:4, s_ratio_l = 20.0, L = L)
    p = (N = N, M = M, u = u, m = m, l = l, ρ = ones(M), ω = zeros(M), λ = reshape(sum(l, dims = 3), N, M), input_type = "constant")
    sol = solve(ODEProblem(dxx!, x0, (0.0, 2.5e10), p), AutoVern7(Rodas5()), save_everystep = false, callback = cb_ss)
    ℵ = Eff_LV_params(p = p, sol = sol).ℵ
    append!(αii_noT, diag(ℵ)); append!(αij_noT, [ℵ[i, j] for i in 1:N for j in 1:N if i != j])
end
function ks_panels!(f, row, x_raw, lab, col, letters)
    logx = log.(abs.(filter(x -> x != 0, x_raw))); logx = logx[logx .> -50]
    d = fit_mle(Normal, logx); D = ExactOneSampleKSTest(logx, d).δ
    ax = Axis(f[row, 1], xlabel = lab, ylabel = "Probability Density")
    hist!(ax, logx, normalization = :pdf, bins = 80, color = (col, 0.3), label = "data (hist)")
    kd = kde(logx); lines!(ax, kd.x, kd.density, color = col, linewidth = 2.5, label = "data (KDE)")
    xs = range(extrema(logx)..., length = 400); lines!(ax, xs, pdf.(d, xs), color = :red, linewidth = 2, label = "fitted Normal(μ, σ)")
    axislegend(ax, position = :lt); Label(f[row, 1, TopLeft()], "($(letters[1]))")
    ax = Axis(f[row, 2], xlabel = lab, ylabel = "Cumulative probability")
    xs = sort(logx); emp = (1:length(xs)) ./ length(xs); fit = cdf.(d, xs); k = argmax(abs.(emp .- fit))
    lines!(ax, xs, emp, color = col, linewidth = 2, label = "empirical CDF"); lines!(ax, xs, fit, color = :red, linewidth = 2, linestyle = :dash, label = "fitted Normal CDF")
    vlines!(ax, [xs[k]], color = :black, linestyle = :dot); text!(ax, xs[k], (emp[k] + fit[k]) / 2, text = " D = $(round(D, digits = 4))", align = (:left, :center))
    axislegend(ax, position = :lt); Label(f[row, 2, TopLeft()], "($(letters[2]))")
    println("$(lab): n = $(length(logx)), KS D = $(round(D, digits = 4))")
end
## (e, f) αi≠j split into pairs within the same module and pairs in different modules (modular_uptake puts species i in module ceil(i/10)),
## each with its own fitted normal: the pooled αi≠j is a mixture of two approximately log-normal groups
same_noT = repeat([cld(i, 10) == cld(j, 10) for i in 1:N for j in 1:N if i != j], n_com)
function ks_group!(f, row, col_k, x_raw, title, col, letter)
    logx = log.(abs.(filter(x -> x != 0, x_raw))); logx = logx[logx .> -50]
    d = fit_mle(Normal, logx); D = ExactOneSampleKSTest(logx, d).δ
    ax = Axis(f[row, col_k], xlabel = L"\log(|α_{i≠j}|)", ylabel = col_k == 1 ? "Probability Density" : "", title = title)
    hist!(ax, logx, normalization = :pdf, bins = 60, color = (col, 0.3))
    xs = range(extrema(logx)..., length = 400); lines!(ax, xs, pdf.(d, xs), color = :red, linewidth = 2)
    xlims!(ax, quantile(logx, 0.0005) - 0.3, quantile(logx, 0.9995) + 0.3)   # axis on the bulk of the data (a few far outliers stretch it)
    text!(ax, 0.97, 0.95, text = "D = $(round(D, digits = 4))", space = :relative, align = (:right, :top))
    Label(f[row, col_k, TopLeft()], "($(letter))")
    println("$(title): n = $(length(logx)), KS D = $(round(D, digits = 4))")
end
f = Figure(fontsize = 24, size = (1300, 1450));
ks_panels!(f, 1, αii_noT, L"\log(|α_{ii}|)", "#FA8328", ("a", "b"))
ks_panels!(f, 2, αij_noT, L"\log(|α_{i≠j}|)", "#015845", ("c", "d"))
ks_group!(f, 3, 1, αij_noT[same_noT], "Within-module pairs ($(round(100mean(same_noT), digits = 1))%)", "#FA8328", "e")
ks_group!(f, 3, 2, αij_noT[.!same_noT], "Between-module pairs", "#376298", "f")
f
save_fig("α_dist_without_temp", f)
