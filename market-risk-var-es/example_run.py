"""
Worked example: a 5-asset equity portfolio, three VaR/ES methodologies,
and a full Basel-style backtest of a 99% historical VaR model over two
years of daily P&L with a deliberately injected volatility regime change.
"""
from __future__ import annotations

import numpy as np

from var_es import (
    parametric_var_es_portfolio,
    monte_carlo_var_es,
    historical_var_es,
    kupiec_pof_test,
    christoffersen_test,
    basel_traffic_light,
    rolling_historical_var_backtest,
)


def build_synthetic_portfolio(seed: int = 42):
    rng = np.random.default_rng(seed)
    n_assets = 5
    vols = np.array([0.012, 0.018, 0.010, 0.022, 0.015])  # daily vol
    corr = np.full((n_assets, n_assets), 0.35)
    np.fill_diagonal(corr, 1.0)
    cov = np.outer(vols, vols) * corr
    mean_returns = np.array([0.0003, 0.0002, 0.0004, 0.0001, 0.0003])
    weights = np.array([0.30, 0.20, 0.25, 0.10, 0.15])
    return weights, mean_returns, cov, vols, rng


def main() -> None:
    weights, mean_returns, cov, vols, rng = build_synthetic_portfolio()
    alpha = 0.99

    print("=" * 70)
    print("1-day 99% VaR/ES, three methodologies")
    print("=" * 70)

    var_p, es_p = parametric_var_es_portfolio(weights, mean_returns, cov, alpha, dist="normal")
    print(f"Parametric (Normal):      VaR={var_p:.4%}  ES={es_p:.4%}")

    var_t, es_t = parametric_var_es_portfolio(weights, mean_returns, cov, alpha, dist="t", dof=5)
    print(f"Parametric (Student-t,5): VaR={var_t:.4%}  ES={es_t:.4%}")

    var_mc, es_mc, _ = monte_carlo_var_es(
        weights, mean_returns, cov, alpha, n_sims=100_000, dist="normal", random_state=0
    )
    print(f"Monte Carlo (Normal):     VaR={var_mc:.4%}  ES={es_mc:.4%}")

    n_assets = len(weights)
    chol = np.linalg.cholesky(cov)
    n_days = 750  # roughly 3 years
    z = rng.standard_normal((n_days, n_assets))
    daily_returns = mean_returns + z @ chol.T

    # Inject a stress regime (correlated vol spike + drawdown) into the
    # back half of the sample to see whether the backtest actually catches it.
    stress_start = 500
    stress_len = 40
    stress_shock = rng.standard_normal((stress_len, n_assets)) * (vols * 4.0)
    daily_returns[stress_start:stress_start + stress_len] += stress_shock - 0.01

    portfolio_pnl = daily_returns @ weights

    print()
    print("=" * 70)
    print("Rolling 99% historical-VaR backtest (250d window) over 3 years")
    print("=" * 70)
    window = 250
    var_forecasts, breaches = rolling_historical_var_backtest(portfolio_pnl, alpha, window)
    n_obs = len(breaches)
    n_breaches = int(breaches.sum())
    print(f"Observations backtested : {n_obs}")
    print(f"Breaches observed       : {n_breaches}  (expected ~{n_obs * (1 - alpha):.1f})")

    kupiec = kupiec_pof_test(breaches, alpha)
    print(f"\nKupiec POF test: LR={kupiec.lr_stat:.3f}  p-value={kupiec.p_value:.4f}"
          f"  -> {'REJECT' if kupiec.reject_at_5pct else 'accept'} H0 (correct coverage) at 5%")

    christ = christoffersen_test(breaches, alpha)
    print(f"Christoffersen independence: LR={christ.lr_ind:.3f}  p-value={christ.p_value_ind:.4f}")
    print(f"Christoffersen conditional coverage: LR={christ.lr_cc:.3f}  p-value={christ.p_value_cc:.4f}")

    zone = basel_traffic_light(n_breaches, n_obs, alpha)
    print(f"\nBasel traffic-light zone: {zone.upper()}")

    breach_days = np.where(breaches == 1)[0] + window
    if len(breach_days):
        print(f"\nBreach days (index into pnl series): {breach_days.tolist()}")


if __name__ == "__main__":
    main()
