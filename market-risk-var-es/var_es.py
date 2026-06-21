"""
var_es.py

Market risk Value-at-Risk / Expected Shortfall engine with regulatory backtesting.

Estimators:
- Parametric (variance-covariance) VaR/ES under Normal or Student-t P&L.
- Historical simulation VaR/ES.
- Monte Carlo VaR/ES under a correlated multivariate Normal or Student-t
  risk-factor model.

Backtesting (Basel-style):
- Kupiec proportion-of-failures (unconditional coverage) test.
- Christoffersen independence and conditional coverage tests.
- Basel traffic-light zone classification (binomial cumulative probability).

Convention: VaR and ES are reported as POSITIVE loss numbers. P&L is the
signed gain/loss of the portfolio (positive = profit); Loss = -P&L.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple

import numpy as np
from numpy.typing import NDArray
from scipy import stats

Array = NDArray[np.float64]


# ----------------------------------------------------------------------------
# Point-in-time VaR / ES estimators
# ----------------------------------------------------------------------------

def parametric_var_es(
    mu: float,
    sigma: float,
    alpha: float,
    dist: str = "normal",
    dof: Optional[float] = None,
) -> Tuple[float, float]:
    """
    Closed-form VaR/ES for P&L ~ location-scale Normal or Student-t with
    mean `mu` and standard deviation `sigma`, at confidence level `alpha`
    (e.g. 0.99 for 99% VaR).
    """
    if dist == "normal":
        z = stats.norm.ppf(alpha)
        var = -mu + sigma * z
        es = -mu + sigma * stats.norm.pdf(z) / (1 - alpha)
        return float(var), float(es)
    elif dist == "t":
        if dof is None or dof <= 2:
            raise ValueError("Student-t VaR/ES requires dof > 2")
        z = stats.t.ppf(alpha, dof)
        pdf_z = stats.t.pdf(z, dof)
        scale = sigma * np.sqrt((dof - 2) / dof)  # rescale so sigma is std dev
        es_factor = (dof + z ** 2) / (dof - 1) * pdf_z / (1 - alpha)
        var = -mu + scale * z
        es = -mu + scale * es_factor
        return float(var), float(es)
    else:
        raise ValueError(f"unknown dist {dist!r}")


def parametric_var_es_portfolio(
    weights: Array,
    mean_returns: Array,
    cov_matrix: Array,
    alpha: float,
    dist: str = "normal",
    dof: Optional[float] = None,
) -> Tuple[float, float]:
    """Parametric VaR/ES for a portfolio P&L = weights @ asset_returns."""
    weights = np.asarray(weights, dtype=float)
    mean_returns = np.asarray(mean_returns, dtype=float)
    cov_matrix = np.asarray(cov_matrix, dtype=float)
    mu = float(weights @ mean_returns)
    sigma = float(np.sqrt(weights @ cov_matrix @ weights))
    return parametric_var_es(mu, sigma, alpha, dist=dist, dof=dof)


def historical_var_es(pnl: Array, alpha: float) -> Tuple[float, float]:
    """Historical-simulation VaR/ES from a sample of realized/simulated P&L."""
    losses = -np.asarray(pnl, dtype=float)
    var = float(np.quantile(losses, alpha))
    tail = losses[losses >= var]
    es = float(tail.mean()) if tail.size > 0 else var
    return var, es


def monte_carlo_var_es(
    weights: Array,
    mean_returns: Array,
    cov_matrix: Array,
    alpha: float,
    n_sims: int,
    dist: str = "normal",
    dof: Optional[float] = None,
    random_state: Optional[int] = None,
) -> Tuple[float, float, Array]:
    """
    Monte Carlo VaR/ES: simulate correlated asset returns via a Cholesky
    factorization of the covariance matrix, map to portfolio P&L, then take
    the empirical historical-simulation VaR/ES of the simulated P&L.

    Returns (VaR, ES, simulated_pnl).
    """
    rng = np.random.default_rng(random_state)
    weights = np.asarray(weights, dtype=float)
    mean_returns = np.asarray(mean_returns, dtype=float)
    cov_matrix = np.asarray(cov_matrix, dtype=float)
    n_assets = len(weights)
    chol = np.linalg.cholesky(cov_matrix)

    z = rng.standard_normal((n_sims, n_assets))
    if dist == "normal":
        sims = mean_returns + z @ chol.T
    elif dist == "t":
        if dof is None or dof <= 2:
            raise ValueError("Student-t simulation requires dof > 2")
        g = rng.chisquare(dof, n_sims) / dof
        sims = mean_returns + (z @ chol.T) / np.sqrt(g)[:, None]
    else:
        raise ValueError(f"unknown dist {dist!r}")

    pnl = sims @ weights
    var, es = historical_var_es(pnl, alpha)
    return var, es, pnl


# ----------------------------------------------------------------------------
# Backtesting
# ----------------------------------------------------------------------------

@dataclass(frozen=True)
class KupiecResult:
    """Kupiec (1995) proportion-of-failures unconditional coverage test."""
    n_obs: int
    n_breaches: int
    breach_rate: float
    lr_stat: float
    p_value: float
    reject_at_5pct: bool


def kupiec_pof_test(breaches: Array, alpha: float) -> KupiecResult:
    """
    Likelihood-ratio test of H0: true breach probability equals (1 - alpha).
    `breaches` is a 0/1 sequence: 1 where realized loss exceeded the VaR
    forecast on that day.
    """
    b = np.asarray(breaches, dtype=int)
    n = len(b)
    x = int(b.sum())
    p = 1 - alpha
    phat = x / n

    ll_null = x * np.log(p) + (n - x) * np.log(1 - p)
    if x == 0:
        ll_alt = 0.0
    elif x == n:
        ll_alt = 0.0
    else:
        ll_alt = x * np.log(phat) + (n - x) * np.log(1 - phat)

    lr = -2 * (ll_null - ll_alt)
    p_value = float(1 - stats.chi2.cdf(lr, df=1))
    return KupiecResult(n, x, phat, float(lr), p_value, p_value < 0.05)


@dataclass(frozen=True)
class ChristoffersenResult:
    """Christoffersen (1998) independence and conditional-coverage tests."""
    lr_ind: float
    p_value_ind: float
    lr_cc: float
    p_value_cc: float


def christoffersen_test(breaches: Array, alpha: float) -> ChristoffersenResult:
    """
    Tests whether VaR breaches cluster in time (a model with the right
    unconditional breach rate can still fail if breaches arrive in bursts,
    e.g. during a volatility regime the model hasn't adapted to).
    """
    b = np.asarray(breaches, dtype=int)
    n00 = n01 = n10 = n11 = 0
    for prev, curr in zip(b[:-1], b[1:]):
        if prev == 0 and curr == 0:
            n00 += 1
        elif prev == 0 and curr == 1:
            n01 += 1
        elif prev == 1 and curr == 0:
            n10 += 1
        else:
            n11 += 1

    n0, n1 = n00 + n01, n10 + n11
    pi01 = n01 / n0 if n0 > 0 else 0.0
    pi11 = n11 / n1 if n1 > 0 else 0.0
    pi = (n01 + n11) / (n0 + n1) if (n0 + n1) > 0 else 0.0

    def safe_log(x: float) -> float:
        return float(np.log(x)) if x > 0 else 0.0

    ll_restricted = (n00 + n10) * safe_log(1 - pi) + (n01 + n11) * safe_log(pi)
    ll_unrestricted = (
        n00 * safe_log(1 - pi01) + n01 * safe_log(pi01)
        + n10 * safe_log(1 - pi11) + n11 * safe_log(pi11)
    )
    lr_ind = -2 * (ll_restricted - ll_unrestricted)
    p_ind = float(1 - stats.chi2.cdf(lr_ind, df=1))

    kupiec = kupiec_pof_test(b, alpha)
    lr_cc = kupiec.lr_stat + lr_ind
    p_cc = float(1 - stats.chi2.cdf(lr_cc, df=2))
    return ChristoffersenResult(float(lr_ind), p_ind, float(lr_cc), p_cc)


def basel_traffic_light(n_breaches: int, n_obs: int, alpha: float = 0.99) -> str:
    """
    Basel traffic-light backtesting zone, defined via the cumulative binomial
    probability of observing at most `n_breaches` exceptions out of `n_obs`
    trials under the model's stated breach probability (1 - alpha):
      green  : cumulative probability < 95%
      yellow : 95% <= cumulative probability < 99.99%
      red    : cumulative probability >= 99.99%
    This reduces to the standard Basel II table at n_obs=250, alpha=0.99.
    """
    p = 1 - alpha
    cum_prob = stats.binom.cdf(n_breaches, n_obs, p)
    if cum_prob < 0.95:
        return "green"
    elif cum_prob < 0.9999:
        return "yellow"
    else:
        return "red"


def rolling_historical_var_backtest(
    pnl: Array, alpha: float, window: int
) -> Tuple[Array, Array]:
    """
    Rolling historical-simulation VaR backtest: for each day t >= window,
    forecast VaR from the trailing `window` days of P&L, then flag a breach
    if the realized loss on day t exceeds that forecast.

    Returns (var_forecasts, breaches), aligned to pnl[window:].
    """
    pnl = np.asarray(pnl, dtype=float)
    n = len(pnl)
    var_forecasts = np.empty(n - window)
    breaches = np.empty(n - window, dtype=int)
    for t in range(window, n):
        hist_window = pnl[t - window:t]
        var_t, _ = historical_var_es(hist_window, alpha)
        realized_loss = -pnl[t]
        var_forecasts[t - window] = var_t
        breaches[t - window] = int(realized_loss > var_t)
    return var_forecasts, breaches
