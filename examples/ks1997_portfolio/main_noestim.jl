"""
Krusell and Smith (1997)-type economy with a portfolio choice between capital (risky) and a
safe bond in zero net supply, no estimation.

The portfolios are the Devereux and Sutherland (2011) zero-order portfolios, computed on the
state-space solution of the linearized model, see `solve_portfolio_choice`. The calibration
replicates a sequence-space implementation of the same economy (two employment states, log
utility, TFP shock with persistence 0.75), with and without short-sale and borrowing
constraints on the two assets.
"""

using PrettyTables, Printf;

## ------------------------------------------------------------------------------------------
## Header: set up paths, pre-process user inputs, load module
## ------------------------------------------------------------------------------------------

root_dir = replace(Base.current_project(), "Project.toml" => "");
cd(root_dir);

# set up paths for the project
paths = Dict(
    "root" => root_dir,
    "src" => joinpath(root_dir, "src"),
    "bld" => joinpath(root_dir, "bld"),
    "src_example" => @__DIR__,
    "bld_example" => replace(@__DIR__, "examples" => "bld") * "_noestim",
);

# create bld directory for the current example
mkpath(paths["bld_example"]);

# pre-process user inputs for model setup
include(paths["src"] * "/Preprocessor/PreprocessInputs.jl");
include(paths["src"] * "/BASEforHANK.jl");
using .BASEforHANK;

# set BLAS threads to the number of Julia threads, prevents grabbing all
BASEforHANK.LinearAlgebra.BLAS.set_num_threads(Threads.nthreads());

## ------------------------------------------------------------------------------------------
## Steady state and linearization (all liquid wealth earns the return on capital)
## ------------------------------------------------------------------------------------------

m_par = ModelParameters();
ss_full = call_find_steadystate(m_par);
sr_full = call_prepare_linearization(ss_full, m_par);
lr_full = linearize_full_model(sr_full, m_par);

n_par = sr_full.n_par;
ids = sr_full.indexes;
KSS = exp(sr_full.XSS[ids.KSS]);
YSS = exp(sr_full.XSS[ids.YSS]);

## ------------------------------------------------------------------------------------------
## Portfolio choice
## ------------------------------------------------------------------------------------------

# Unconstrained portfolios
port = solve_portfolio_choice(sr_full, lr_full);

# No short sales of capital, and bond holdings above the borrowing limit
portc = solve_portfolio_choice(
    sr_full,
    lr_full;
    lower = zeros(n_par.nb, n_par.nh),
    upper = n_par.mesh_b .- n_par.bmin,
);

mean_holdings(p) = sum(p.risky_holdings .* p.distr_end);
@printf "\n"
pretty_table(
    [
        "Excess return per std. of TFP (%)" 100*port.excess_return[1]*m_par.σ_Z 100*portc.excess_return[1]*m_par.σ_Z
        "Risk premium (%, quarterly)" 100*port.risk_premium 100*portc.risk_premium
        "Aggregate capital holdings" mean_holdings(port) mean_holdings(portc)
        "Share at lower bound" sum(port.distr_end[port.at_lower]) sum(portc.distr_end[portc.at_lower])
        "Share at upper bound" sum(port.distr_end[port.at_upper]) sum(portc.distr_end[portc.at_upper])
    ];
    header = ["", "Unconstrained", "Constrained"],
    title = "Portfolio choice",
    formatters = ft_printf("%.8f"),
)

## ------------------------------------------------------------------------------------------
## IRFs: the portfolios only change the impact of the shock on the wealth distribution
## ------------------------------------------------------------------------------------------

T = 300;
scale = [m_par.σ_Z];
irf_exo, _ = compute_irfs_portfolio(port.shock_impact_exogenous, lr_full, sr_full; T, scale);
irf_unc, _ = compute_irfs_portfolio(port.shock_impact, lr_full, sr_full; T, scale);
irf_con, _ = compute_irfs_portfolio(portc.shock_impact, lr_full, sr_full; T, scale);

## ------------------------------------------------------------------------------------------
## Outputs
## ------------------------------------------------------------------------------------------

using DelimitedFiles
writedlm(
    paths["bld_example"] * "/portfolios.csv",
    vcat(
        ["b" "eq_unc_h1" "eq_unc_h2" "eq_con_h1" "eq_con_h2"],
        hcat(n_par.grid_b, port.risky_holdings, portc.risky_holdings),
    ),
    ',',
);
writedlm(
    paths["bld_example"] * "/irfs.csv",
    vcat(
        ["K_exo" "Y_exo" "K_unc" "Y_unc" "K_con" "Y_con"],
        hcat(
            KSS .* irf_exo[ids.K, :, 1],
            YSS .* irf_exo[ids.Y, :, 1],
            KSS .* irf_unc[ids.K, :, 1],
            YSS .* irf_unc[ids.Y, :, 1],
            KSS .* irf_con[ids.K, :, 1],
            YSS .* irf_con[ids.Y, :, 1],
        ),
    ),
    ',',
);

## ------------------------------------------------------------------------------------------
## Highly persistent shocks: no truncation horizon is involved in the state-space solution
## ------------------------------------------------------------------------------------------

m_par_pers = m_par;
@set! m_par_pers.ρ_Z = 0.995;
lr_pers = linearize_full_model(sr_full, m_par_pers);
port_pers = solve_portfolio_choice(sr_full, lr_pers);
@printf "\nRisk premium (%%, quarterly) with ρ_Z = %.3f: %.8f\n" m_par.ρ_Z 100 * port.risk_premium
@printf "Risk premium (%%, quarterly) with ρ_Z = %.3f: %.8f\n" m_par_pers.ρ_Z 100 * port_pers.risk_premium

@printf "\nDone.\n"
