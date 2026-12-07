"""
    PortfolioResults

Results of [`solve_portfolio_choice`](@ref), the Devereux and Sutherland (2011) zero-order
portfolio solution for the one-asset model.

Fields

  - `risky_holdings`: holdings of the risky asset as a function of end-of-period liquid
    wealth and current productivity, `(nb, nh)`.
  - `exposure`: `risky_holdings` minus the holdings implied by the linearized model (all
    liquid wealth in the risky asset), `(nb, nh)`.
  - `excess_return`: response of the excess return to unit innovations of each shock,
    including the feedback of the portfolios, vector of length `nshocks`.
  - `risk_premium`: expected excess return of the risky asset (second order).
  - `shock_impact`: impact of unit innovations on the state vector with endogenous
    portfolios, `(nstates, nshocks)`.
  - `shock_impact_exogenous`: the same without the portfolio choice.
  - `mu_growth`: response of each household type's expected log marginal utility to unit
    innovations, `(nb, nh, nshocks)`.
  - `gap`: covariance of marginal utility growth with the excess return, minus the common
    value across unconstrained households, `(nb, nh)`. Zero for unconstrained households;
    negative (positive) for households at the lower (upper) bound.
  - `at_lower`, `at_upper`: indicators for binding portfolio constraints, `(nb, nh)`.
  - `distr_end`: steady-state distribution over end-of-period liquid wealth and current
    productivity, `(nb, nh)`.
  - `shock_names`: the shocks, in the order used above.
"""
struct PortfolioResults
    risky_holdings::Matrix{Float64}
    exposure::Matrix{Float64}
    excess_return::Vector{Float64}
    risk_premium::Float64
    shock_impact::Matrix{Float64}
    shock_impact_exogenous::Matrix{Float64}
    mu_growth::Array{Float64,3}
    gap::Matrix{Float64}
    at_lower::BitMatrix
    at_upper::BitMatrix
    distr_end::Matrix{Float64}
    shock_names::Vector{Symbol}
end

"""
    solve_portfolio_choice(sr, lr; kwargs...)

Solve for the steady-state (zero-order) portfolios of heterogeneous households between a
risky and a safe asset, using the method of Devereux and Sutherland (2011, JEEA) on the
state-space solution of the linearized one-asset model.

# Setting

The linearized model is one in which all liquid wealth earns the realized return
`risky_return`. Households may additionally trade a safe asset, whose return is known one
period in advance. Up to first order both assets pay the same expected return, so the
portfolio is not determined by the linearized model. It is pinned down by a second-order
approximation of the portfolio Euler equation, which only requires first-order accurate
solutions: for each household with end-of-period wealth `b'` and productivity `h`,

```math
\\mathrm{Cov}_t\\left( \\hat\\lambda_{t+1}(b',h), \\hat r^x_{t+1} \\right) = \\text{const.},
```

where ``\\hat\\lambda_{t+1}`` is the innovation to the household's expected log marginal
utility of consumption and ``\\hat r^x_{t+1}`` the innovation to the excess return. The
constant is the negative of the risk premium.

A household that holds `e(b',h)` in the risky asset receives, relative to the linearized
model, the wealth transfer ``(e(b',h) - b') \\hat r^x_{t+1}``. To first order, the
portfolios therefore only matter through a redistribution of wealth on impact of the
shocks: they change the impact of the shocks on the distribution, but not the law of motion
(`LOMstate`) or the policy rules (`State2Control`). Because the state-space solution already
contains the response to any perturbation of the distribution, portfolios follow from a
single linear system, see [`portfolio_system`](@ref).

# Arguments

  - `sr::SteadyResults`, `lr::LinearResults`: steady state and linear solution.

# Keyword Arguments

  - `risky_return::Symbol = :RK`: aggregate variable that is the (gross, log) return on the
    risky asset. Liquid wealth must earn this return in the linearized model.
  - `shocks::Vector{Symbol} = shock_names`: shocks against which households hedge.
  - `shock_cov`: covariance matrix of the shocks; default is diagonal with the variances
    `σ_shock^2` from `sr.m_par`.
  - `safe_supply::Float64 = 0.0`: net supply of the safe asset.
  - `lower`, `upper`: bounds on the holdings of the risky asset, `(nb, nh)` arrays or
    `nothing` (no bound).
  - `max_iter::Int = 200`: maximum number of active-set iterations with bounds.
  - `verbose::Bool = sr.n_par.verbose`

# Returns

  - [`PortfolioResults`](@ref)

The impulse responses with endogenous portfolios follow from starting the linearized model
at `shock_impact` instead of a unit vector, see [`compute_irfs_portfolio`](@ref).
"""
function solve_portfolio_choice(
    sr::SteadyResults,
    lr::LinearResults;
    risky_return::Symbol = :RK,
    shocks::Vector{Symbol} = shock_names,
    shock_cov::Union{Nothing,AbstractMatrix} = nothing,
    safe_supply::Float64 = 0.0,
    lower::Union{Nothing,AbstractMatrix} = nothing,
    upper::Union{Nothing,AbstractMatrix} = nothing,
    max_iter::Int = 200,
    verbose::Bool = sr.n_par.verbose,
)
    n_par = sr.n_par
    nb, nh = n_par.nb, n_par.nh
    n = nb * nh

    if isnothing(shock_cov)
        shock_cov = Diagonal([getfield(sr.m_par, Symbol("σ_", s))^2 for s in shocks])
    end

    # Elements of the linear system
    sys = portfolio_system(sr, lr; risky_return = risky_return, shocks = shocks)

    # Innovation to the excess return, without the feedback of portfolios
    x0 = sys.return_shocks
    v0 = dot(x0, shock_cov * x0)
    @assert v0 > 0.0 "The return on the risky asset does not respond to the shocks."

    # Covariance of marginal utility growth and excess return, without portfolio choice
    c0 = sys.mu_shocks * (shock_cov * x0)

    # Effect of the portfolios: on marginal utility through the redistribution of wealth,
    # and through the feedback of redistribution on the excess return itself. The system is
    # linear in the exposure τ = e - b' and the scaled risk premium, see Devereux and
    # Sutherland (2011), eq. (43):
    #   A * τ - b = -c0,   distr_end' * τ = -safe_supply
    A = v0 .* (sys.mu_transfers .+ Diagonal(sys.mu_own)) .- c0 * sys.return_transfers'
    w = sys.distr_end[:]

    τ_lo = isnothing(lower) ? fill(-Inf, n) : (lower .- n_par.mesh_b)[:]
    τ_hi = isnothing(upper) ? fill(Inf, n) : (upper .- n_par.mesh_b)[:]
    @assert all(τ_lo .<= τ_hi) "Lower bounds on risky holdings exceed upper bounds."

    # Active-set iteration (a single linear solve if there are no bounds)
    at_lo = falses(n)
    at_hi = falses(n)
    τ = zeros(n)
    b_scaled = 0.0
    gap = zeros(n)
    converged = false
    iter = 0
    while !converged && iter < max_iter
        iter += 1
        free = .!(at_lo .| at_hi)
        τ[at_lo] .= τ_lo[at_lo]
        τ[at_hi] .= τ_hi[at_hi]
        nf = count(free)
        fixed = .!free

        # Solve for the free exposures and the scaled risk premium
        lhs = [A[free, free] -ones(nf); w[free]' 0.0]
        rhs = [
            -c0[free] .- A[free, fixed] * τ[fixed]
            -safe_supply - dot(w[fixed], τ[fixed])
        ]
        sol = lhs \ rhs
        τ[free] .= sol[1:nf]
        b_scaled = sol[end]

        # Desire to hold more (positive) or less (negative) of the risky asset
        gap .= A * τ .+ c0 .- b_scaled

        # Update the active set: bind violated bounds, release wrongly bound households
        new_lo = (free .& (τ .< τ_lo)) .| (at_lo .& (gap .< 0.0))
        new_hi = (free .& (τ .> τ_hi)) .| (at_hi .& (gap .> 0.0))
        converged = (new_lo == at_lo) && (new_hi == at_hi)
        at_lo, at_hi = new_lo, new_hi
        if verbose && !(isnothing(lower) && isnothing(upper))
            @printf "Portfolio choice: iteration %d, %d at lower and %d at upper bound.\n" iter count(
                at_lo,
            ) count(at_hi)
        end
    end
    if !converged
        @warn "Portfolio choice: active-set iteration did not converge."
    end

    # Undo the scaling by the feedback of portfolios on the excess return
    ρ = dot(sys.return_transfers, τ)
    @assert abs(1.0 - ρ) > 1e-8 "Portfolio feedback on the excess return is degenerate."
    x = x0 ./ (1.0 - ρ)
    risk_premium = -b_scaled / (1.0 - ρ)^2
    gap ./= (1.0 - ρ)^2

    # Impact of the shocks on the states: shock itself plus redistribution of wealth
    shock_impact = sys.shock_impact .+ (sys.transfers_states * τ) * x'

    # Innovation to expected log marginal utility: default plus own and others' transfers
    mu_growth =
        sys.mu_shocks .+ (sys.mu_transfers * τ) * x' .+ (sys.mu_own .* τ) * x'

    if verbose
        @printf "Portfolio choice: risk premium %.6e, std. dev. of excess return %.6e.\n" risk_premium sqrt(
            dot(x, shock_cov * x),
        )
    end

    return PortfolioResults(
        reshape(τ, nb, nh) .+ n_par.mesh_b,
        reshape(τ, nb, nh),
        x,
        risk_premium,
        shock_impact,
        sys.shock_impact,
        reshape(mu_growth, nb, nh, length(shocks)),
        reshape(gap, nb, nh),
        reshape(at_lo, nb, nh),
        reshape(at_hi, nb, nh),
        sys.distr_end,
        shocks,
    )
end

"""
    portfolio_system(sr, lr; risky_return = :RK, shocks = shock_names)

Extract from the state-space solution the elements needed for the Devereux and Sutherland
(2011) portfolio solution of the one-asset model, see [`solve_portfolio_choice`](@ref).

Households are indexed by end-of-period liquid wealth `b'` (on the grid) and current
productivity `h`, `n = nb * nh` types. A unit transfer to type `i` is a unit increase of
the liquid wealth with which households of that type enter the next period.

# Returns

A named tuple with

  - `shock_impact`: `(nstates, nshocks)`, unit innovations of the shocks.
  - `transfers_states`: `(nstates, n)`, response of the distribution states to transfers.
  - `return_shocks`: `(nshocks,)`, response of the risky return to the shocks
    (``R_2`` in Devereux and Sutherland).
  - `return_transfers`: `(n,)`, response of the risky return to transfers (``R_1``).
  - `mu_shocks`: `(n, nshocks)`, response of expected log marginal utility of each
    household type to the shocks (``D_2``).
  - `mu_transfers`: `(n, n)`, response of expected log marginal utility to transfers
    through the distribution, i.e., in general equilibrium (``D_1``).
  - `mu_own`: `(n,)`, direct response of expected log marginal utility of a household type
    to a transfer to itself.
  - `distr_end`: `(nb, nh)`, steady-state distribution over household types.
"""
function portfolio_system(
    sr::SteadyResults,
    lr::LinearResults;
    risky_return::Symbol = :RK,
    shocks::Vector{Symbol} = shock_names,
)
    n_par, m_par, indexes = sr.n_par, sr.m_par, sr.indexes

    @assert isa(n_par.model, OneAsset) "Portfolio choice is implemented for the OneAsset model."
    @assert isa(n_par.distribution_states, CDFStates) &&
            isa(n_par.transition_type, LinearTransition) &&
            isa(n_par.transf_CDF, LinearTransformation) "Portfolio choice requires CDFStates, LinearTransition, and LinearTransformation."

    nb, nh = n_par.nb, n_par.nh
    n = nb * nh
    gx, hx = lr.State2Control, lr.LOMstate
    nstates = size(hx, 1)
    grid_b = n_par.grid_b
    Π = n_par.Π

    ## Steady-state policies, marginal utilities, and distribution -------------------------

    transform_elements = transformation_elements(sr, n_par.model, n_par.distribution_states)
    X0 = zeros(n_par.ntotal)
    _, pfSS, _, _ = Fsys(
        X0,
        X0,
        sr.XSS,
        m_par,
        n_par,
        indexes,
        sr.compressionIndexes,
        transform_elements,
        false,
    )
    x_pol = pfSS.x_n_star
    b_pol = pfSS.b_n_star

    # Marginal utility and its derivative with respect to beginning-of-period wealth
    mu = mutil(x_pol, m_par)
    dmu_db = -m_par.ξ .* mu ./ x_pol .* dx_db(x_pol, b_pol, sr)

    # Expected marginal utility of a household that saved b' in productivity state h
    Emu = mu * Π'

    # Distribution over end-of-period wealth and current productivity (lottery)
    distrSS = cdf_to_pdf(sr.distrSS.CDF)
    distr_end = zeros(nb, nh)
    for hh = 1:nh, bb = 1:nb
        j = clamp(searchsortedlast(grid_b, b_pol[bb, hh]), 1, nb - 1)
        ω = (b_pol[bb, hh] - grid_b[j]) / (grid_b[j + 1] - grid_b[j])
        distr_end[j, hh] += (1.0 - ω) * distrSS[bb, hh]
        distr_end[j + 1, hh] += ω * distrSS[bb, hh]
    end

    ## Response of the distribution states to transfers ------------------------------------

    # A marginal transfer to households with end-of-period wealth grid_b[bb] moves mass to
    # the next grid point (lottery), before the productivity transition takes place.
    transfers_states = zeros(nstates, n)
    idx_CDF = indexes.distr.CDF
    dPDF = zeros(nb, nh)
    for hh = 1:nh, bb = 1:nb
        dPDF .= 0.0
        lo, hi = bb < nb ? (bb, bb + 1) : (bb - 1, bb)
        mass = distr_end[bb, hh] / (grid_b[hi] - grid_b[lo])
        for hp = 1:nh
            dPDF[lo, hp] -= mass * Π[hh, hp]
            dPDF[hi, hp] += mass * Π[hh, hp]
        end
        # States are deviations of the CDF over wealth, conditional on productivity
        transfers_states[idx_CDF, bb + (hh - 1) * nb] .= cumsum(dPDF; dims = 1)[1:(end - 1)]
    end

    ## Response of marginal utility on the grid to the states ------------------------------

    # Marginal values are stored as (compressed) log-inverse marginal utilities
    idx_vf = indexes.valueFunction.b .- nstates
    dlogV = zeros(n, nstates)
    for ss = 1:nstates
        dlogV[:, ss] .=
            -m_par.ξ .* uncompress(
                sr.compressionIndexes[1][1],
                gx[idx_vf, ss],
                transform_elements.DC,
                transform_elements.IDC,
                n_par.model,
            )
    end

    # The marginal value is the marginal utility times the return on liquid wealth
    dlogRRL = gx[indexes.RRL - nstates, :]
    dlogRRD = gx[indexes.RRD - nstates, :]
    saver = (n_par.mesh_b .> 0.0)[:]
    dlogmu = dlogV .- saver * dlogRRL' .- (.!saver) * dlogRRD'

    # Expected log marginal utility of a household that saved b' in productivity state h:
    # sum_h' Π(h,h') mu(b',h') dlogmu(b',h') / sum_h' Π(h,h') mu(b',h')
    Edlogmu = zeros(n, nstates)
    dlogmu3 = reshape(dlogmu, nb, nh, nstates)
    Edlogmu3 = reshape(Edlogmu, nb, nh, nstates)
    for ss = 1:nstates
        Edlogmu3[:, :, ss] .= ((mu .* dlogmu3[:, :, ss]) * Π') ./ Emu
    end

    ## Collect -----------------------------------------------------------------------------

    shock_impact = zeros(nstates, length(shocks))
    for (i, s) in enumerate(shocks)
        shock_impact[getfield(indexes, s), i] = 1.0
    end

    dlogR = gx[getfield(indexes, risky_return) - nstates, :]

    return (
        shock_impact = shock_impact,
        transfers_states = transfers_states,
        return_shocks = shock_impact' * dlogR,
        return_transfers = transfers_states' * dlogR,
        mu_shocks = Edlogmu * shock_impact,
        mu_transfers = Edlogmu * transfers_states,
        mu_own = ((dmu_db * Π') ./ Emu)[:],
        distr_end = distr_end,
    )
end

"""
    dx_db(x_pol, b_pol, sr)

Derivative of the steady-state consumption policy with respect to beginning-of-period
liquid wealth: central differences on the grid, one-sided at the boundaries, and the return
on liquid wealth for borrowing-constrained households.
"""
function dx_db(x_pol::AbstractMatrix, b_pol::AbstractMatrix, sr::SteadyResults)
    grid_b = sr.n_par.grid_b
    nb = length(grid_b)
    RRL = exp(sr.XSS[sr.indexes.RRLSS])
    RRD = exp(sr.XSS[sr.indexes.RRDSS])
    Tc = exp(sr.XSS[sr.indexes.TcSS])

    dx = similar(x_pol)
    dx[2:(nb - 1), :] .= (x_pol[3:nb, :] .- x_pol[1:(nb - 2), :]) ./ (grid_b[3:nb] .- grid_b[1:(nb - 2)])
    dx[1, :] .= (x_pol[2, :] .- x_pol[1, :]) ./ (grid_b[2] - grid_b[1])
    dx[nb, :] .= (x_pol[nb, :] .- x_pol[nb - 1, :]) ./ (grid_b[nb] - grid_b[nb - 1])

    # Constrained households consume any additional resources
    RRi = RRL .* (sr.n_par.mesh_b .> 0.0) .+ RRD .* (sr.n_par.mesh_b .<= 0.0)
    constrained = b_pol .<= grid_b[1]
    dx[constrained] .= RRi[constrained] ./ Tc

    return dx
end

"""
    compute_irfs_portfolio(shock_impact, lr, sr; T = 1000, scale = ones(nshocks))

Impulse responses of all states and controls for the initial state `shock_impact[:, i] *
scale[i]`, e.g. `shock_impact` from [`solve_portfolio_choice`](@ref).

# Returns

  - `IRFs`, `IRFs_lvl`: arrays `(nstates + ncontrols, T, nshocks)` of (level) impulse
    responses, as returned by `compute_irfs`.
"""
function compute_irfs_portfolio(
    shock_impact::AbstractMatrix,
    lr::LinearResults,
    sr::SteadyResults;
    T::Int = 1000,
    scale::AbstractVector = ones(size(shock_impact, 2)),
)
    gx, hx = lr.State2Control, lr.LOMstate
    nstates = size(hx, 1)
    ncontrols = size(gx, 1)
    nshocks = size(shock_impact, 2)

    IRFs = zeros(nstates + ncontrols, T, nshocks)
    IRFs_lvl = fill(NaN64, size(IRFs))
    idx = [getfield(sr.indexes, Symbol(j)) for j in aggr_names]
    idxSS = [getfield(sr.indexes, Symbol(j, "SS")) for j in aggr_names]
    for i = 1:nshocks
        S_t = shock_impact[:, i] .* scale[i]
        for t = 1:T
            IRFs[1:nstates, t, i] .= S_t
            IRFs[(nstates + 1):end, t, i] .= gx * S_t
            S_t = hx * S_t
        end
        IRFs_lvl[idx, :, i] .= exp.(sr.XSS[idxSS] .+ IRFs[idx, :, i])
    end

    return IRFs, IRFs_lvl
end
