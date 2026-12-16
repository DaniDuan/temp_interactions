include("./sim_frame.jl");

########### Defining functions #################
using LsqFit, GLM
k = 0.0000862
temp_SS(T, params) = params[1] .* exp.((-params[2]./k) * ((1 ./T) .-(1/Tr)))./(1 .+ (params[2]./(params[4] .- params[2])) .* exp.(params[4]/k * (1 ./params[3] .- 1 ./T)))
## Sharpe-Schoolfield TPC above, params = [B0, E, Tpk, Ed] (stored in the *_fitted.csv files and used for plotting).
## For fitting, the same curve is parameterised as [B0, E, Tpk, ΔE] with Ed = E + ΔE, so that bounds keep Ed > E,
## with B0 ≥ 0, E ≥ 0, 0 °C ≤ Tpk ≤ 100 °C and ΔE > 0.
temp_SS_fit(T, p) = p[1] .* exp.((-p[2]./k) .* ((1 ./T) .- (1/Tr))) ./ (1 .+ (p[2]./p[4]) .* exp.(((p[2] + p[4])/k) .* (1 ./p[3] .- 1 ./T)))
SS_lower = [0.0, 0.0, 273.15, 1.0e-3]; SS_upper = [Inf, Inf, 273.15 + 100, Inf]
from_fit(p) = [p[1], p[2], p[3], p[2] + p[4]]   # [B0, E, Tpk, ΔE] -> [B0, E, Tpk, Ed]
fit_SS(x, y, p0) = curve_fit(temp_SS_fit, x, y, p0; lower = SS_lower, upper = SS_upper)

countnonmiss(vec) = count(x -> !ismissing(x), vec)

function get_init_param(αs, nt)
    k = 0.0000862; Tr = 273.15+10
    Temp_rich = range(0, nt-1, length = nt)
    x = -1/k .* (1 ./(Temp_rich .+273.15) .- 1/Tr)
    α = [mean(log.(abs.(αs[t]))) for t in 1:nt]
    Nα = sum(countnonmiss.(αs))
    T_m = Temp_rich[argmax(α)]
    B_m = α[Int(Tr-273.15+1)]

    # subset = α[Temp_rich .< (T_m - 2)]
    clean = α[.!ismissing.(α)]
    x_c = x[.!ismissing.(α)]
    # clean_sub = subset[.!ismissing.(subset)]
    # clean_x = x[Temp_rich .< (T_m - 2)][.!ismissing.(x[Temp_rich .< (T_m - 2)])]
    # X = hcat(ones(length(clean_x)), clean_x)
    # E_m = coef(lm(X, clean_sub))[2]
    E_m = maximum(diff(clean)./diff(x_c))
    Ed = 3.5
    temp = collect(Temp_rich .+273.15)

    allα = abs.(vcat(αs...))
    nm_index = .!ismissing.(allα)
    temp_all = vcat([repeat([temp[t]], length(αs[t])) for t in 1:nt]...)
    temp_all = temp_all[nm_index]
    allα = allα[nm_index]
    return Nα, B_m, E_m, T_m, Ed,temp_all, allα
end 

function calculate_r2(model, xdata, ydata)
    y_pred = temp_SS_fit(xdata, model.param)   # model from fit_SS
    ss_res = sum((ydata .- y_pred).^2)
    ss_tot = sum((ydata .- mean(ydata)).^2)
    r_square = 1 - ss_res / ss_tot
    return r_square
end

function try_params(αs, nt, iters = 1000)
    Nα, B_m, E_m, T_m, Ed_m, temp_all, allα = get_init_param(αs, nt)
    E_m = max(E_m, 0.1)                     # starting values must lie within the bounds
    Tp = T_m + 273.15
    best_AIC = Inf
    init_in = [exp(B_m), E_m/2, Tp, max(Ed_m - E_m/2, 0.1)]   # [B0, E, Tpk, ΔE]; kept if no start converges
    for i in 1:iters
        E = rand(Uniform(0, E_m))
        init_v = [exp(rand(Normal(B_m, 5))), E, Tp, max(Ed_m - E, 0.1)]
        try
            AIC_ss = AIC(fit_SS(temp_all, allα, init_v), Nα)
            if AIC_ss < best_AIC
                best_AIC, init_in = AIC_ss, init_v
            end
        catch e
        end
    end
    return Nα, init_in, best_AIC, temp_all, allα
end

