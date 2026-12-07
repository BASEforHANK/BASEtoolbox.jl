## Production -----------------------------------------------------------------------------

# Production function
output(Z, K, N, m_par) = Z * K^m_par.α * N^(1 - m_par.α)

# Real wages that firms pay
wage(mc, Z, K, N, m_par) = mc * (1 - m_par.α) * Z * (K / N)^m_par.α

# Real rental rate of capital, absent utilization-adjusted depreciation
interest(mc, Z, K, N, m_par) = mc * m_par.α * Z * (K / N)^(m_par.α - 1.0) - m_par.δ_0

## Profits --------------------------------------------------------------------------------

# There are no profits in this economy (perfect competition, no unions). All aggregate
# variables of the package are expressed in logs, so profit variables are set to this
# numerically irrelevant, strictly positive constant.
const tiny_profits = 1.0e-12

## Financial markets ----------------------------------------------------------------------

# Borrowing rate, as function of lending rate and parameters
borrowing_rate_ss(RRL, m_par) = RRL

## Transfers ------------------------------------------------------------------------------

function transfer_scheme(n_par, m_par, args_hh_prob)
    return zeros(size(n_par.grid_h))
end
