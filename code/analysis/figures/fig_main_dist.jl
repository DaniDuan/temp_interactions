include(joinpath(@__DIR__, "common.jl"))

## Fig. 3 for one run set: SET = "main", "rho0" or "rho1"
## data: ../data/<SET>/summary_stability_rho_chesson.jld2 from analysis/process_div_sta.jl
## (a) distributions of log|αii| and log|αj≠i| per temperature, inset: Var(log|αj≠i|) and Var(log u);
## (b) mean αii and αj≠i (± SE); (c) mean αj≠i/αii
## the matrix sketch in panel (c) of v8 was added by hand and is not drawn here
@load check_file(summary_file(SET)) all_ii_collect_1 all_ij_collect_1 dℵij_collect_1
mask_bad_α!(all_ii_collect_1, all_ij_collect_1, dℵij_collect_1)   # drop communities with |α| > α_MAX (common.jl)
n_com = length(all_ii_collect_1[1]) ÷ N

############## summaries ##############
αii_ρ1, αii_err_ρ1 = mean_se_T(all_ii_collect_1)   # mean ± SE, skipping communities that failed (stored as NaN)
αij_ρ1, αij_err_ρ1 = mean_se_T(all_ij_collect_1)
keep_d(v) = filter(x -> isfinite(x) && -100 <= x <= 100, v)
αij_d_1 = [mean(keep_d(dℵij_collect_1[t])) for t in 1:num_temps]
αij_d_err_1 = [(v = keep_d(dℵij_collect_1[t]); std(v)/sqrt(length(v))) for t in 1:num_temps]
## variance of log|αj≠i| within each community, averaged over communities
n_off = N*(N-1)
αij_ρ1_var = [mean(filter(isfinite, [var(log.(abs.(all_ij_collect_1[t][(c-1)*n_off+1:c*n_off]))) for c in 1:n_com])) for t in 1:num_temps]
## variance of log(total uptake) across species (traits only)
var_u = [(p = example_params(SET; T = 273.15+Temp_rich[t]); var(log.(vec(sum(p.u, dims = 2))))) for t in 1:num_temps]   # traits of the set (its ρ)

############## plotting ##############
cs = temp_colors

function density_panel!(ax, data_by_T)
    for i in 1:num_temps
        x = log.(abs.(data_by_T[i])); x = x[isfinite.(x)]
        isempty(x) && continue
        kd = kde(x; npoints = 300, boundary = (-22.0, 3.0))
        lines!(ax, kd.x, kd.density, color = (cs[i], 0.6), linewidth = 3)
        poly!(ax, kd.x, kd.density, color = (cs[i], 0.2))
    end
end

f = Figure(fontsize = 30, size = (1800, 1800));
ax2 = Axis(f[1,1], limits = ((-22.0, 3.0), nothing), xlabel = L"\text{Intraspecific interaction strength } (\log(|α_{ii}|))", ylabel = "Probability Density", xlabelsize = 35, ylabelsize = 35)
density_panel!(ax2, all_ii_collect_1)
Label(f[1,1, TopLeft()], "(a)")
ax3 = Axis(f[1,2], limits = ((-22.0, 3.0), nothing), xlabel = L"\text{Interspecific interaction strength } (\log(|α_{j≠i}|))", xlabelsize = 35)
density_panel!(ax3, all_ij_collect_1)
Colorbar(f[1,3], colorrange = [0, 30], colormap = cs, label = "Temperature")
## inset: Var(log|αj≠i|) (left axis) and Var(log u) (right axis)
ins1 = Axis(f[1,2], width = Relative(0.18), height = Relative(0.36), halign = 0.93, valign = 0.96, xlabel = "T (°C)", ylabel = L"Var(\log(α_{j≠i}))",
            xlabelsize = 26, ylabelsize = 26, xticklabelsize = 20, yticklabelsize = 20, ylabelpadding = 6, xgridvisible = false, ygridvisible = false, backgroundcolor = :white)
ins2 = Axis(f[1,2], width = Relative(0.18), height = Relative(0.36), halign = 0.93, valign = 0.96, ylabel = L"Var(\log(u))", yaxisposition = :right,
            ylabelsize = 26, yticklabelsize = 20, ylabelpadding = 6, xticklabelsvisible = false, xlabelvisible = false, xgridvisible = false, ygridvisible = false)
hidespines!(ins2); linkxaxes!(ins1, ins2)
lines!(ins1, Temp_rich, αij_ρ1_var, color = ("#FA8328", 0.9), linewidth = 4)
lines!(ins2, Temp_rich, var_u, color = ("#0758AE", 0.9), linewidth = 4)
Legend(f[1,2], [LineElement(color = ("#FA8328", 0.9), linewidth = 4), LineElement(color = ("#0758AE", 0.9), linewidth = 4)], ["α", "u"],
       tellheight = false, tellwidth = false, halign = 0.87, valign = 0.94, framevisible = false, labelsize = 22)

ax1 = Axis(f[2,1], xlabel = "Temperature (°C)", ylabel = L"\text{Mean interaction strength } (\bar{α} \pm \text{SE})", xlabelsize = 35, ylabelsize = 35)
band!(ax1, Temp_rich, αii_ρ1 .- αii_err_ρ1, αii_ρ1 .+ αii_err_ρ1, color = ("#FA8328", 0.2))
lines!(ax1, Temp_rich, αii_ρ1, color = ("#FA8328", 0.8), linewidth = 5, label = L"\bar{α}_{ii}")
band!(ax1, Temp_rich, αij_ρ1 .- αij_err_ρ1, αij_ρ1 .+ αij_err_ρ1, color = ("#015845", 0.2))
lines!(ax1, Temp_rich, αij_ρ1, color = ("#015845", 0.8), linewidth = 5, label = L"\bar{α}_{j≠i}")
axislegend(ax1, position = :lb)
Label(f[2,1, TopLeft()], "(b)")

ax4 = Axis(f[2,2], xlabel = "Temperature (°C)", ylabel = "Inter-intraspecific Interaction Ratio\n(αⱼᵢ/αᵢᵢ for j = 1,...,N)", xlabelsize = 35, ylabelsize = 35)
band!(ax4, Temp_rich, αij_d_1 .- αij_d_err_1, αij_d_1 .+ αij_d_err_1, color = ("#F8BA17", 0.3))
lines!(ax4, Temp_rich, αij_d_1, color = ("#F8BA17", 0.8), linewidth = 5, label = L"\overline{α_{j≠i}/α_{ii}}")
axislegend(ax4, position = :ct)
Label(f[2,2, TopLeft()], "(c)")
f
save_fig("distα_$(SET)", f)

println("mean αii at 0/15/30 °C: ", round.(αii_ρ1[[1, 16, 31]], sigdigits = 3), "; mean αij: ", round.(αij_ρ1[[1, 16, 31]], sigdigits = 3))
println("mean αj≠i/αii at 0/15/30 °C: ", round.(αij_d_1[[1, 16, 31]], digits = 3), "; T of minimum: ", Temp_rich[argmin(αij_d_1)])
println("Var(log|αj≠i|) at 0/15/30 °C: ", round.(αij_ρ1_var[[1, 16, 31]], digits = 3), "; T of minimum: ", Temp_rich[argmin(αij_ρ1_var)])
