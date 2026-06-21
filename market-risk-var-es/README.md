# Market Risk: VaR / Expected Shortfall Engine with Basel-Style Backtesting

A market-risk VaR/ES engine implementing the three standard estimation
methodologies and the regulatory backtests used to validate them.

## What's here

**Estimation (`var_es.py`)**

- **Parametric (variance-covariance)** VaR/ES in closed form, under Normal
  or Student-*t* P&L.
- **Historical simulation** VaR/ES from an empirical P&L sample.
- **Monte Carlo** VaR/ES: correlated multivariate Normal or Student-*t*
  risk-factor simulation via Cholesky factorization of the covariance
  matrix, then empirical VaR/ES of the simulated P&L.

VaR/ES are reported as **positive loss numbers** at a confidence level
$\alpha$ (e.g. 99%). For Normal P&L with mean $\mu$ and std dev $\sigma$:

$$
\mathrm{VaR}_\alpha = -\mu + \sigma\,\Phi^{-1}(\alpha), \qquad
\mathrm{ES}_\alpha = -\mu + \sigma\,\frac{\phi(\Phi^{-1}(\alpha))}{1-\alpha}.
$$

**Backtesting**

- **Kupiec (1995) proportion-of-failures test** — likelihood-ratio test of
  whether the realized breach rate matches the model's stated $1-\alpha$.
- **Christoffersen (1998) independence / conditional-coverage tests** —
  catches the failure mode Kupiec alone misses: a model with the *right*
  long-run breach rate whose breaches arrive in clusters (e.g. it hasn't
  adapted to a new vol regime).
- **Basel traffic-light zone** — green/yellow/red classification from the
  cumulative binomial probability of the observed breach count, which
  reduces to the standard Basel II 250-day/99% table.

## Quick start

```bash
pip install -r requirements.txt
python3 -m pytest tests/ -q
python3 example_run.py
```

## What the example shows

`example_run.py` builds a 5-asset equity portfolio, compares all three
VaR/ES methods, then runs a 3-year rolling 250-day historical-VaR backtest
with a **deliberately injected volatility/drawdown regime** in the back
half of the sample. The point isn't to show a model that passes — it's to
show the backtest doing its job: breaches cluster right after the
injected stress, Kupiec and Christoffersen both reject the model at the
5% level, and the Basel zone moves to yellow. A 250-day trailing-window
historical VaR is structurally slow to react to regime changes; this is
the textbook illustration of why.

## Notes on scope

This is a standalone methodology reference, not a production risk system:
no real market data feed, no multi-curve risk-factor mapping, no
P&L-attribution/unexplained-P&L checks that a real model-validation
function would also run alongside backtesting. Treat the synthetic
portfolio and injected stress scenario as illustrative, not calibrated to
any specific historical episode.
