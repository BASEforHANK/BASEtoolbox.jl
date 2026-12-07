"""
    compute_args_hh_prob_ss(K, m_par, n_par)

This function calculates the arguments (parameters, variables) that are needed for the
household problem, stored in `args_hh_prob` based on the list `args_hh_prob_names` from
`input_aggregate_names.jl`. These arguments will be packed and unpacked using the macros
[`@write_args_hh_prob`](@ref) (or [`@write_args_hh_prob_ss`](@ref)) and
[`@read_args_hh_prob`](@ref) (or [`@read_args_hh_prob_ss`](@ref)).

This function takes in the current capital stock `K` and the model and numerical parameters
as well as (user-specified) functions and then computes the relevant steady state values.
That means, all the necessary arguments must follow from `K` or steady state assumptions in
the parameter structs.

The function is used in [`BASEforHANK.SteadyState.Kdiff()`](@ref) to find the stationary
equilibrium of the household block of the model and in
[`BASEforHANK.PerturbationSolution.prepare_linearization()`](@ref) to prepare the
linearization of the model.

# Arguments

  - `K::Float64`: Capital stock
  - `m_par::ModelParameters`, `n_par::NumericalParameters`

# Returns

  - `args_hh_prob::Vector`: Vector of arguments for the household problem, see list
    `args_hh_prob_names` in `input_aggregate_names.jl` and the macros `@write_args_hh_prob`
    and `@write_args_hh_prob_ss`
"""
function compute_args_hh_prob_ss(K, m_par, n_par)

    # Stationary distribution of productivity
    distr_h = (n_par.Π^1000)[1, :]

    # No markups
    mc = 1.0 ./ m_par.μ
    mcw = 1.0 ./ m_par.μw

    # Assumption on TFP
    Z = m_par.Z

    # Assumption on Htilde in steady state
    Htilde = n_par.Htilde

    # Assumption on q in steady state
    q = m_par.q

    # No taxes (unemployment insurance is part of the productivity grid)
    Tlev = 1.0
    Tprog = 1.0
    Tc = 1.0
    Tk = 1.0
    Tbar = 1.0

    # Assumption
    σ = 1.0

    # Hprog in steady state
    Hprog = dot(distr_h, (n_par.grid_h ./ Htilde) .^ scale_Hprog((Tprog .- 1.0), m_par))
    @assert Hprog ≈ 1.0

    # Exogenous labor supply
    N = 1.0

    # Calculate interest rate using interest function
    RK_before_taxes = 1.0 .+ interest(mc, Z, K, N, m_par)

    # Calculate capital return net of capital return tax
    RK = (RK_before_taxes .- 1.0) .* (1.0 .- (Tk .- 1.0)) .+ 1.0

    # Calculate wage that firms face using wage function
    wF = wage(mc, Z, K, N, m_par)

    # Calculate output using output function
    Y = output(Z, K, N, m_par)

    # No-arbitrage condition for returns
    RRL = RK

    # Assumption on RRD in steady state
    RRD = borrowing_rate_ss(RRL, m_par)

    # No profits
    Π_E = tiny_profits
    Π_U = tiny_profits

    # Calculate wage that households face
    wH = mcw .* wF

    # Package variables for the household block, see list args_hh_prob_names
    @write_args_hh_prob()

    # Return
    return args_hh_prob
end
