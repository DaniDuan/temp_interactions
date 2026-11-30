## TPC panels of effective interactions, for any run set
## with an example community (cluster/single_com.jl + fit_ij.jl + collect_ij.jl)
include(joinpath(@__DIR__, "common.jl"))

num_temps_1c = 38
Temp_1c = range(0, num_temps_1c-1, length = num_temps_1c); temp_1c = collect(Temp_1c .+ 273.15)
k_B = 0.0000862
temp_SS(T, params) = params[1] .* exp.((-params[2]./k_B) * ((1 ./T) .-(1/Tr)))./(1 .+ (params[2]./(params[4] .- params[2])) .* exp.(params[4]/k_B * (1 ./params[3] .- 1 ./T)))
df_names = ["B0","E","Th","Ed","AIC","r2"]
read_fit(file) = DataFrame(CSV.read(check_file(file), DataFrame, header=false), df_names)
## fits kept for the densities: E > 0, B0 > 0, 0 °C < Tpk < 50 °C, r² > 0.9 
keep_fit(d) = d[(d.E .> eps()) .& (d.B0 .> eps()) .& (273.15 .< d.Th .< 323.15) .& (d.r2 .> 0.9), :]

## everything a TPC panel needs for one set
function tpc_data(set)
    ii = read_fit(joinpath(results_dir(set), "αii_fitted.csv"))
    ij = read_fit(joinpath(results_dir(set), "αij_fitted.csv"))
    d = load_vars(check_file(joinpath(data_dir(set), "1com0.jld2")), :all_ℵii, :all_ℵij)
    p0 = example_params(set)
    fits = vcat(keep_fit(ii), keep_fit(ij))
    println("$(set): fits kept αii $(nrow(keep_fit(ii)))/$(nrow(ii)), αij $(nrow(keep_fit(ij)))/$(nrow(ij)); ",
            "median Eα $(round(median(fits.E), digits = 2)) eV, Tpk,α $(round(median(fits.Th) - 273.15, digits = 2)) °C")
    return (ii = ii, ij = ij, ℵii = d.all_ℵii, ℵij = d.all_ℵij, p0 = p0, fits = fits)
end

grid_ind = (idx = collect(CartesianIndices(zeros(5, 5))); vcat(diag(idx), [idx[i,j] for i in 1:5 for j in 1:5 if i != j]))

## a density with its median line and a dotted pointer to the median value
function density_median!(ax, v, col, line_col, y_label, x_label, top; unit = "", align = :left)
    density!(ax, v, color = (col, 0.6), strokewidth = 3, strokecolor = col)
    m = median(v)
    lines!(ax, [m, m], [0, top], linestyle = :dash, color = (line_col, 0.9), linewidth = 5)
    lines!(ax, [m, x_label], [y_label, y_label], linestyle = :dot, color = (line_col, 0.9), linewidth = 3)
    text!(ax, x_label, y_label, text = "$(round(m, digits = 2))$(unit)", align = (align, :center), fontsize = 20, color = line_col)
end
peak_density(vs) = maximum(maximum(kde(v).density) for v in vs)

## one row of three panels into grid position f[row, 1:3]: (a) 25 example TPCs (5 αii, 20 αj≠i), (b) E, (c) Tpk
function tpc_row!(f, row, D; labels = ("(a)", "(b)", "(c)"), first_row = true)
    g = f[row, 1] = GridLayout()
    Box(g[1:5, 1:5], linestyle = :solid, color = :white)
    for i in 1:25
        Random.seed!(i); n = rand(1:5)
        ax = Axis(g[grid_ind[i][1], grid_ind[i][2]], ygridvisible = false, xgridvisible = false); hidedecorations!(ax)
        if i <= 5
            k = 5*(n-1) + i; α = [D.ℵii[t][k] for t in 1:num_temps_1c]; par = collect(D.ii[k, 1:4]); col = "#FA8328"
        else
            k = 20*(n-1) + (i-5); α = [D.ℵij[t][k] for t in 1:num_temps_1c]; par = collect(D.ij[k, 1:4]); col = "#015845"
        end
        scatter!(ax, Temp_1c, abs.(α), color = "#5676A5", alpha = 0.9)
        all(par .== 0) || lines!(ax, Temp_1c, abs.(temp_SS(temp_1c, par)), color = (col, 0.7), linewidth = 5)   # failed fits are stored as zeros
    end
    ax_l = Axis(g[1:5, 1:5], xlabel = "Temperature", ylabel = "|α|", xlabelsize = 35, ylabelsize = 35)
    hidedecorations!(ax_l, label = false); hidespines!(ax_l)
    lines!(ax_l, [0, 1], [1, 0], color = (:black, 1.0), linewidth = 3, linestyle = :dash)
    Label(g[1, 1, TopLeft()], labels[1])

    Eu, Em, Eα = D.p0.E[:,1], D.p0.E[:,2], D.fits.E
    top = 1.15 * peak_density([Eu, Em, Eα])
    ax2 = Axis(f[row, 2], xlabel = "E", ylabel = "Probability Density", xlabelsize = 35, ylabelsize = 35, ygridvisible = false, xgridvisible = false)
    xlims!(ax2, nothing, 7); ylims!(ax2, 0, top)
    density_median!(ax2, Eu, "#FF9776", "#AD5525", 0.56*top, 3.5, top; unit = " ev")
    density_median!(ax2, Em, "#E8C99E", "#F8BA17", 0.875*top, 3.5, top; unit = " ev")
    density_median!(ax2, Eα, "#C25E8B", "#601210", 0.375*top, 3.5, top; unit = " ev")
    first_row && Legend(f[row, 2], [[PolyElement(color = (c, 0.6), strokecolor = c, strokewidth = 3)] for c in ["#FF9776", "#E8C99E", "#C25E8B"]],
           [L"E_u", L"E_m", L"E_α"], tellheight = false, tellwidth = false, halign = :right, valign = :top, framevisible = false)
    Label(f[row, 2, TopLeft()], labels[2])

    Tu, Tm, Tα = D.p0.Tp[:,1] .- 273.15, D.p0.Tp[:,2] .- 273.15, D.fits.Th .- 273.15
    top = 1.15 * peak_density([Tu, Tm, Tα])
    ax3 = Axis(f[row, 3], xlabel = "Tₚₖ", ylabel = "Probability Density", xlabelsize = 35, ylabelsize = 35, ygridvisible = false, xgridvisible = false)
    xlims!(ax3, 0, 60); ylims!(ax3, 0, top)   # fixed 0-60 °C as in TPCα_rho_v5, so the °C labels at 20 stay inside the panel
    density_median!(ax3, Tu, "#82AC6D", "#12473D", 0.71*top, 20, top; unit = " °C", align = :right)
    density_median!(ax3, Tm, "#C1C6E8", "#9585B4", 0.42*top, 20, top; unit = " °C", align = :right)
    density_median!(ax3, Tα, "#5676A5", "#0758AE", 0.79*top, 20, top; unit = " °C", align = :right)
    first_row && Legend(f[row, 3], [[PolyElement(color = (c, 0.6), strokecolor = c, strokewidth = 3)] for c in ["#82AC6D", "#C1C6E8", "#5676A5"]],
           [L"T_{pk,u}", L"T_{pk,m}", L"T_{pk,α}"], tellheight = false, tellwidth = false, halign = :right, valign = :top, framevisible = false)
    Label(f[row, 3, TopLeft()], labels[3])
end
