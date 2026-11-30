## SI: thermal response of mean equilibrium resource (R*) and consumer (C*) abundance, mean ± SE across communities,
## for the maximal (ρ = -1), main (ρ = -0.5) and minimal (ρ = 0) trade-off (panels for sets whose summaries are downloaded)
## Communities in which some resource never reaches steady state are left out: under constant supply a resource that no surviving
## consumer takes up keeps accumulating (e.g. main, community 623 at 0 °C: mean R* ≈ 9e10). They are flagged by mean R* > R_MAX;
## all other communities have mean R* of about 0.1-0.5.
include(joinpath(@__DIR__, "common.jl"))
sets = filter(s -> isfile(survivors_file(s)), ["rho1", "main", "rho0"])
titles = Dict("rho1" => "ρ ≈ -1 (maximal trade-off)", "main" => "ρ = -0.5", "rho0" => "ρ = 0 (minimal trade-off)")
f = Figure(fontsize = 30, size = (800 * length(sets), 750));
axR = Axis[]; axC = Axis[]   # shared scales: resource axis shown only on the left of the first panel, consumer axis only on the right of the last
for (c, s) in enumerate(sets)
    d = load_vars(survivors_file(s), :meanR_collect_1, :meanC_collect_1)
    unsettled = [isfinite.(d.meanR_collect_1[t]) .& (d.meanR_collect_1[t] .> R_MAX) for t in 1:num_temps]   # R_MAX in common.jl
    n_un = sum(sum, unsettled)
    n_un > 0 && println("$(s): left out $(n_un) community × temperature case(s) with mean R* > $(R_MAX): ",
                        join(["$(Temp_rich[t]) °C: community $(findall(unsettled[t]))" for t in 1:num_temps if any(unsettled[t])], "; "))
    R, R_e = mean_se_T([d.meanR_collect_1[t][.!unsettled[t]] for t in 1:num_temps])
    C, C_e = mean_se_T([d.meanC_collect_1[t][.!unsettled[t]] for t in 1:num_temps])
    ax1 = Axis(f[1, c], title = titles[s], xlabel = "Temperature (°C)", ylabel = c == 1 ? "Resource Abundance" : "", yticklabelsvisible = c == 1, yticksvisible = c == 1)
    ax2 = Axis(f[1, c], ylabel = c == length(sets) ? "Consumer Abundance" : "", yaxisposition = :right, yticklabelsvisible = c == length(sets), yticksvisible = c == length(sets),
               ygridvisible = false, xgridvisible = false, xticklabelsvisible = false, xlabelvisible = false)
    push!(axR, ax1); push!(axC, ax2)
    hidespines!(ax2); linkxaxes!(ax1, ax2)
    band!(ax1, Temp_rich, R .- R_e, R .+ R_e, color = ("#F8BA17", 0.3)); lines!(ax1, Temp_rich, R, color = ("#F8BA17", 0.9), linewidth = 4)
    band!(ax2, Temp_rich, C .- C_e, C .+ C_e, color = ("#376298", 0.3)); lines!(ax2, Temp_rich, C, color = ("#376298", 0.9), linewidth = 4)
    c == 1 && axislegend(ax1, [LineElement(color = "#F8BA17", linewidth = 4), LineElement(color = "#376298", linewidth = 4)], ["Resource", "Consumer"], position = :rt)
    Label(f[1, c, TopLeft()], "($('a' + c - 1))")
    println("$(s): mean R* peaks at $(Temp_rich[argmax(R)]) °C; mean C* at 0/15/30 °C: ", round.(C[[1, 16, 31]], digits = 1))
end
linkyaxes!(axR...); linkyaxes!(axC...)
colgap!(f.layout, 30)
f
save_fig("abundance_R_C", f)
