# Steady state values that are given already:
# - outputs of `Ksupply`, in particular: KSS, BSS
# - all variables in args_hh_prob_names
# - all variables in distr_names

## Shocks
ZSS = m_par.Z

## Further assumptions (partly also used in args_hh_prob)
mcSS = 1.0 ./ m_par.μ
mcwSS = 1.0 ./ m_par.μw

# production side
wFSS = wage(mcSS, ZSS, KSS, NSS, m_par)
YSS = output(ZSS, KSS, NSS, m_par)
ISS = m_par.δ_0 * KSS
Π_FSS = Π_ESS # zero profits, numerically irrelevant constant

# financial market
BDSS = -aggregate_asset(distrSS, :b, n_par, 0.0)
TotalAssetsSS = KSS

# fiscal side
RK_before_taxesSS = ((RKSS - 1.0) ./ (1.0 - (TkSS - 1.0))) + 1.0

# resource constaint
CSS = YSS - ISS
