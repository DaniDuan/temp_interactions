"""
Function for calculating effective Lotka-Volterra parameters.
It is necessary to supply the parameters p and an ODEProbelm
solution containing equilibrium values for the system in
question. verbose = true allows the function to return the
partial derivative vector as well as the A matrix.

"""

function Eff_LV_params(; p, sol) #, verbose = false

## Parameters are unpacked from dictionary and loaded into variables
    M, N, l, ρ, ω, m, u, λ = p.M, p.N, p.l, p.ρ, p.ω, p.m, p.u, p.λ

## We define a Kroenecker delta function
    δ(x, y) = ==(x, y)

## Equilibrium values are loaded into their respective vectors
    Ceq = sol[1:N, end]
    Req = sol[(N+1):(N+M), end]
    # uptake response to resource at equilibrium and its derivative (fR = Req, fp = 1 for linear uptake; Monod if Ks given)
    fR = [uptake_R(p, R) for R in Req]
    fp = [uptake_dR(p, R) for R in Req]

## LV parameters are initialized
    A = zeros(M, M) # A matrix
    ∂R = zeros(M, N) # Partial derivative vector
    ℵ = zeros(N, N) # Interaction matrix
    O = zeros(N) # Dummy variable for calculating r
    P = zeros(N) # Dummy variable for calculating r
    r = zeros(N) # Effective growth rates

## Calculating the A matrix from MiCRM parameters and equilibrium solutions
    if p.input_type == "self-renewing"
        R_all = sol.u[length(sol.t)][N+1:N+M]
        r_self = fill(1,p.M) .* exp.((-0.32./0.0000862) * ((1/p.T)-(1/283.15)))./(1 .+ (0.32./(3.5 .- 0.32)) .* exp.(3.5/0.0000862 * (1 ./(273.15+25) .- 1/p.T)))
        A = [(r_self[α] - 2*r_self[α]/p.Kc[α] * R_all[α] + sum(l[i, α, β] * u[i, β] * fp[β] * Ceq[i] - u[i, β] * fp[β] * Ceq[i] * δ(α, β) for i in 1:N)) for α in 1:M, β in 1:M]
    elseif p.input_type == "constant"
        A = [(sum(l[i, β, α] * u[i, β] * fp[β] * Ceq[i] - u[i, β] * fp[β] * Ceq[i] * δ(α, β) for i in 1:N)) for α in 1:M, β in 1:M] # leakage into α from uptake of β: l[i, β, α] (as in dx_v2.jl)
    else 
        A = [(-ω[α] * δ(α, β) + sum(l[i, β, α] * u[i, β] * fp[β] * Ceq[i] - u[i, β] * fp[β] * Ceq[i] * δ(α, β) for i in 1:N)) for α in 1:M, β in 1:M] # supply loss -ω only on the diagonal
    end 
## Precompute repeated values
    invA = inv(A)
    A_thing = u .* (1 .- λ) 

## Calculating partial derivatives of eq resources with respect to consumers
    ## consumption of β by j minus leakage into β by j (from its uptake of every γ)
    ∂R = [sum(invA[α, β] * (u[j, β] * fR[β] - sum(u[j, γ] * fR[γ] * l[j, γ, β] for γ in 1:M)) for β in 1:M) for α in 1:M, j in 1:N]

## Calculating interaction matrix
    ℵ = [sum(A_thing[i, α] * fp[α] * ∂R[α, j] for α in 1:M) for i in 1:N, j in 1:N]

## Calculating components of the intrinsic growth rates
    O = [sum(A_thing[i, α] * fR[α] for α in 1:M) for i in 1:N]

    P = [dot(ℵ[i, :], Ceq) for i in 1:N]
    
## Calculating effective intrinsic growth rates
    r = O .- P .- m

    ## Check verbose value and return corresponding parameter dictionary
    # if verbose == false
        return (ℵ = ℵ, r = r, N = N)
    # else
    #     return (ℵ = ℵ, r = r, N = N, ∂R = ∂R, A = A)
    # end
end


# @time p_lv = Eff_LV_params(p=p, sol=sol);
