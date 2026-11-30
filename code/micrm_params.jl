

def_m(N, M, kw) = ones(N)
def_ρ(N, M, kw) = ones(M)
def_ω(N, M, kw) = ones(M)
# resource carrying capacity (chemostat, self-renewing): Kc from kwargs (scalar or length-M vector), default 5
def_Kc(N, M, kw) = (Kc = get(kw, :Kc, 5.0); Kc isa AbstractVector ? Float64.(Kc) : fill(Float64(Kc), M))
def_u(N, M, kw) = copy(rand(Distributions.Dirichlet(M, 1.0), N)')

# leakage: l[i, α, :] = where species i's leakage from uptake of α goes (Dirichlet), summing to L[i]
# L is read from kwargs (scalar or length-N vector, e.g. per-species L = rand(Normal(0.3, 0.04), N))
def_l(N, M, kw::AbstractDict) = def_l(N, M, kw[:L])
function def_l(N, M, L)
    # Random.seed!(6)
    l = zeros(N, M, M)
    ϕ = fill(1.0, M)
    dD = Dirichlet(ϕ[:])
    for i = 1:N
        for α = 1:M
            l[i, α, :] = rand(dD) * L[i]
        end
    end
    return l
end

function generate_params(N, M; f_m=def_m, f_ρ=def_ρ, f_ω=def_ω, f_Kc=def_Kc, f_u=def_u, f_l=def_l, kwargs...)
    kw = Dict{Symbol, Any}(kwargs) # for temp, include: T, ρ_t, Tr, Ed, L
    L = kw[:L] isa Number ? fill(Float64(kw[:L]), N) : kw[:L]; kw[:L] = L
    # optional: ω, Kc (scalar or vector) for the supply functions (F_ω in sim_frame.jl, def_Kc); defaults 0.3 and 5
    # optional: f_u = modular_uptake, f_l = modular_leakage (with N_modules, s_ratio, n_byproducts, s_ratio_l) for structured communities
    # optional: Ks (e.g. Ks=2.0) switches to Monod uptake with u as umax; omit Ks for linear uptake (default)

    tt, B, E, Tp = temp_trait(N, kw)
    push!(kw, :tt => tt)

    # consumers
     m = f_m(N, M, kw)
     u = f_u(N, M, kw)

     # Adding in the trade-off between growth and yield (0.1 to 0.7 for leakage & -2 to 4 for log(u_i))
     #  L = 0.1 .* log.(sum(u,dims = 2)) .+ 0.3
    # L = (log.(sum(u,dims = 2)) .+ 2) ./ 6 # -2 < min(log(u_i)), 4 > max(log(u_i)) 
     
     l = f_l(N, M, kw)

    #  ## Calculating total leakage of consumers per resource
    # for i in 1:N
    #     for α in 1:M
    #         λ[i, α] = sum(l[i, α, :])
    #     end
    # end
    λ = reshape(sum(l , dims = 3), N, M)

     # resources
     ρ = f_ρ(N, M, kw)
     ω = f_ω(N, M, kw)
     Kc = f_Kc(N, M, kw)

     # guild membership from modular_uptake (nothing otherwise)
     guild_assign = get(kw, :guild_assign, nothing); n_preferred_resources = get(kw, :n_preferred_resources, nothing)

     kw_nt = (; kwargs...)
     p_nt = (N=N, M=M, u=u, m=m, l=l, ρ=ρ, ω=ω, Kc = Kc, λ=λ, L = L, B, E, Tp, guild_assign, n_preferred_resources)
    #  p_nt = (N=N, M=M, u=u, m=m, l=l, ρ=ρ, ω=ω, λ=λ)

     out = Base.merge(kw_nt, p_nt) # generated values take precedence over kwargs with the same name (e.g. scalar ω, Kc, L)

     return out #(N=N, M=M, u=u, m=m, l=l, ρ=ρ, ω=ω, λ=λ)
 end

# p = generate_params(N, M; f_u=F_u, f_m=F_m, f_ρ=F_ρ, f_ω=F_ω, T=T, ρ_t=ρ_t, Tr=Tr, Ed=Ed)
# # p.Eϵ
# u = p.u 
# u_sum = log.(sum(u,dims = 2))
# L = 0.1 .* u_sum .+ 0.3
# (u_sum .+2 ) ./ 6

# =============================================================================
# Modular (structured) uptake and leakage, from temp_diversity (code/Base/micrm_params.jl)
# use with generate_params(...; f_u = modular_uptake, f_l = modular_leakage, N_modules, s_ratio, n_byproducts, s_ratio_l, ...)
# =============================================================================

## uptake with contiguous resource guilds: resources 1:M split into N_modules blocks, species assigned to guilds in order;
## within-guild uptake boosted by s_ratio (scalar or length-N; high = specialist, 1 = no structure); row i sums to u_sum[i]
function modular_uptake(N, M; N_modules, s_ratio, u_sum=nothing)
    @assert 1 <= N_modules <= M "N_modules must be between 1 and M"
    sr = s_ratio isa Number ? fill(Float64(s_ratio), N) : Float64.(s_ratio)
    @assert length(sr) == N "s_ratio vector length must equal N"
    sR = M ÷ N_modules; dR = M - N_modules * sR
    sizes = fill(sR, N_modules); sizes[1:dR] .+= 1
    guild_start = cumsum([1; sizes[1:end-1]]); guild_end = cumsum(sizes)
    guild_assign = [min(ceil(Int, i * N_modules / N), N_modules) for i in 1:N]
    u = zeros(N, M)
    for i in 1:N
        g = guild_assign[i]
        u_raw = rand(M)
        u_raw[guild_start[g]:guild_end[g]] .*= sr[i]
        u[i, :] = u_raw ./ sum(u_raw)
    end
    us = isnothing(u_sum) ? fill(2.5, N) : u_sum
    u .*= reshape(us, N, 1)
    return u, guild_assign, sizes[guild_assign]
end

## wrapper for generate_params: total uptake from the TPCs (kw[:tt][:, 1]) if T is given
function modular_uptake(N, M, kw)
    u_sum = haskey(kw, :T) ? kw[:tt][:, 1] : nothing
    u, guild_assign, block_sizes = modular_uptake(N, M; N_modules = kw[:N_modules], s_ratio = kw[:s_ratio], u_sum = u_sum)
    kw[:guild_assign] = guild_assign; kw[:n_preferred_resources] = block_sizes
    return u
end

## directed leakage: resources ordered by decreasing complexity, leakage from α boosted (by s_ratio_l) into α, ..., α + nb,
## never backwards; nb = n_byproducts (Integer, or UnitRange drawn per species and resource); s_ratio_l = 1 is random leakage;
## row l[i, α, :] sums to L[i]
function modular_leakage(N, M; n_byproducts, s_ratio_l, L)
    n_byproducts isa Integer || n_byproducts isa UnitRange || error("n_byproducts must be an Integer or UnitRange, e.g. 2 or 2:4")
    @assert minimum(n_byproducts) >= 0 && maximum(n_byproducts) < M "n_byproducts must be between 0 and M-1"
    l = zeros(N, M, M)
    for i in 1:N, α in 1:M
        nb = n_byproducts isa Integer ? n_byproducts : rand(n_byproducts)
        w = rand(M)
        w[α:min(α + nb, M)] .*= s_ratio_l
        l[i, α, :] = L[i] .* w ./ sum(w)
    end
    return l
end

modular_leakage(N, M, kw) = modular_leakage(N, M; n_byproducts = kw[:n_byproducts], s_ratio_l = kw[:s_ratio_l], L = kw[:L])
