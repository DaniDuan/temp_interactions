"
To include temperature function 
"

function temp_trait(N, kw) 
    k = 0.0000862 # Boltzman constant
    @unpack T, Tr, Ed= kw
    B,E,Tp = randtemp_param(N, kw)
    # temp_p = B .* exp.((-E./k) * ((1/T)-(1/Tr)))#./(1 .+ (E./(Ed .- E)) .* exp.(Ed/k * (1 ./Tp .- 1/T)))
    temp_p = B .* exp.((-E./k) * ((1/T)-(1/Tr)))./(1 .+ (E./(Ed .- E)) .* exp.(Ed/k * (1 ./Tp .- 1/T)))
    # Eϵ = (B[:,2] .* (E[:,1] .- E[:,2]))./(B[:,1]*(1-L)-B[:,2])  #m0(Eu − Em)/(u0(1 − l) − m0)
    return temp_p, B, E, Tp
end

## (log B0, E) pairs for N species, redrawing any species with E ≤ 0 (2026-11-16): a negative activation energy makes the
## Sharpe-Schoolfield denominator cross zero ~10 °C above Tpk, giving negative or exploding rates (≈0.8% of E_u, 2.1% of E_m
## were negative). Redrawing the whole pair keeps the B0-E covariance, i.e. a bivariate normal truncated to E > 0.
function draw_E_positive(d, N)
    x = rand(d, N)
    bad = findall(x[2, :] .<= 0)
    while !isempty(bad)
        x[:, bad] = rand(d, length(bad))
        bad = bad[x[2, bad] .<= 0]
    end
    return x
end

function randtemp_param(N, kw)
    @unpack L, T, ρ_t, Tr, Ed = kw
    L_v = mean(L)
    B0_m = -1.50; B0_CUE = 0.20 # median(CUE0); two-digit values (were -1.4954, 0.1953 before 2026-11-07)
    B0_u = log(exp(B0_m) / (1 - L_v - B0_CUE))
    B0_var = 0.17 .* abs.([B0_u B0_m]); E_mean = [0.81 0.57]; E_var =  0.14 .* E_mean # two-digit values (were [0.8146 0.5741], 0.1364)
    ## sensitivity test of the trait means (run sets um_* in cluster/run_sets.jl): kwargs B0_u, B0_m replace the mean log u and log m at Tr;
    ## the variances stay at the default values above, so only the means change
    B0 = [get(kw, :B0_u, B0_u) get(kw, :B0_m, B0_m)]
    ## sensitivity test of the mean activation energies (run sets E_* in cluster/run_sets.jl): kwargs E_u, E_m replace the means;
    ## E_var stays at the default values above, so only the means change
    E_mean = [get(kw, :E_u, E_mean[1]) get(kw, :E_m, E_mean[2])]
    ## Lax et al. 2020 test (run set laxTPC in cluster/run_sets.jl): kwargs Bvar_u, Evar_u, ρ_u replace the variance of log u at Tr, the variance
    ## of E_u and the correlation between them for uptake only (from Boltzmann fits to their growth rates, analysis/lax_trade_off.jl); off by default
    B0_var = [get(kw, :Bvar_u, B0_var[1]) B0_var[2]]; E_var = [get(kw, :Evar_u, E_var[1]) E_var[2]]
    ρ_uv = [get(kw, :ρ_u, ρ_t[1]) ρ_t[end]]
    cov_xy = ρ_uv .* B0_var.^0.5 .* E_var .^ 0.5
    meanv = [B0 ; E_mean]
    cov_u = [B0_var[1] cov_xy[1]; cov_xy[1] E_var[1]]
    cov_m = [B0_var[2] cov_xy[2]; cov_xy[2] E_var[2]]
    allu = draw_E_positive(MvNormal(meanv[:,1], cov_u), N)
    allm = draw_E_positive(MvNormal(meanv[:,2], cov_m), N)
    B = [exp.(allu[1,:]) exp.(allm[1,:])]
    E = [allu[2,:] allm[2,:]]

    Tpu = 273.15 .+ rand(Normal(35, 5), N)
    Tpm = Tpu .+ 3
    Tp = [Tpu Tpm]
    # Tp = [0.0 0.0]

    return B,E,Tp
end 
