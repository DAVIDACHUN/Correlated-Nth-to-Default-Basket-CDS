"""
portfolio_credit_risk.py

Portfolio credit risk: expected loss, a single-factor copula Monte Carlo
loss distribution (captures finite-pool concentration/granularity effects),
and the Basel ASRF / Vasicek closed-form large-homogeneous-pool
approximation used as a cross-check and as the basis of Basel IRB capital.

Core model:
  Obligor i defaults if a latent variable X_i falls below a PD-implied
  threshold. Dependence across obligors is introduced via a single
  systematic factor M shared by all obligors:
      X_i = sqrt(rho)*M + sqrt(1-rho)*eps_i        (Gaussian copula)
  with an optional Student-t variant (common chi-square mixing variable)
  for fatter joint tails / tail dependence.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional, Tuple

import numpy as np
from numpy.typing import NDArray
from scipy.stats import norm, t as student_t

Array = NDArray[np.float64]


@dataclass(frozen=True)
class Obligor:
    name: str
    pd: float    # probability of default over the horizon
    lgd: float   # loss given default, fraction of exposure in [0, 1]
    ead: float   # exposure at default, in currency units


def expected_loss(obligors: List[Obligor]) -> float:
    """Portfolio expected loss = sum_i PD_i * LGD_i * EAD_i."""
    return sum(o.pd * o.lgd * o.ead for o in obligors)


def simulate_portfolio_losses(
    obligors: List[Obligor],
    rho: float,
    n_sims: int,
    dist: str = "gaussian",
    dof: Optional[float] = None,
    random_state: Optional[int] = None,
) -> Array:
    """
    Single-factor copula Monte Carlo of the portfolio loss distribution.

    Returns an array of simulated portfolio losses, length n_sims.
    """
    rng = np.random.default_rng(random_state)
    n = len(obligors)
    pds = np.array([o.pd for o in obligors])
    lgds = np.array([o.lgd for o in obligors])
    eads = np.array([o.ead for o in obligors])

    common_factor = rng.standard_normal(n_sims)
    idiosyncratic = rng.standard_normal((n_sims, n))
    y = np.sqrt(rho) * common_factor[:, None] + np.sqrt(1 - rho) * idiosyncratic

    if dist == "gaussian":
        x = y
        thresholds = norm.ppf(pds)
    elif dist == "t":
        if dof is None or dof <= 2:
            raise ValueError("Student-t copula requires dof > 2")
        mixing = rng.chisquare(dof, n_sims) / dof
        x = y / np.sqrt(mixing)[:, None]  # marginally standard Student-t(dof)
        thresholds = student_t.ppf(pds, dof)
    else:
        raise ValueError(f"unknown dist {dist!r}")

    defaults = x <= thresholds[None, :]
    losses = defaults * (lgds[None, :] * eads[None, :])
    return losses.sum(axis=1)


def var_es_from_losses(losses: Array, alpha: float) -> Tuple[float, float]:
    """Empirical VaR/ES of a simulated portfolio loss distribution."""
    var = float(np.quantile(losses, alpha))
    tail = losses[losses >= var]
    es = float(tail.mean()) if tail.size else var
    return var, es


def vasicek_capital(pd: float, lgd: float, rho: float, alpha: float) -> Tuple[float, float]:
    """
    Basel ASRF closed-form result for an infinitely granular, single-factor
    Gaussian-copula pool: the worst-case default rate (WCDR) at confidence
    alpha is

        WCDR(alpha) = Phi( (Phi^-1(PD) + sqrt(rho)*Phi^-1(alpha)) / sqrt(1-rho) )

    Returns (EL_rate, UL_rate) as fractions of exposure, where UL_rate is
    the (pre-maturity-adjustment) IRB capital requirement: LGD*WCDR - EL.
    Because the systematic factor is shared and the pool is infinitely
    granular, this is exactly additive across obligors even with
    heterogeneous PD/LGD -- see portfolio_vasicek_capital.
    """
    z_pd = norm.ppf(pd)
    z_alpha = norm.ppf(alpha)
    wcdr = norm.cdf((z_pd + np.sqrt(rho) * z_alpha) / np.sqrt(1 - rho))
    el_rate = pd * lgd
    ul_rate = lgd * wcdr - el_rate
    return el_rate, ul_rate


def portfolio_vasicek_capital(obligors: List[Obligor], rho: float, alpha: float) -> Tuple[float, float]:
    """ASRF capital aggregated across obligors (additive by construction;
    does NOT capture finite-pool concentration risk -- compare against
    simulate_portfolio_losses for that)."""
    el_total = 0.0
    ul_total = 0.0
    for obligor in obligors:
        el_rate, ul_rate = vasicek_capital(obligor.pd, obligor.lgd, rho, alpha)
        el_total += el_rate * obligor.ead
        ul_total += ul_rate * obligor.ead
    return el_total, ul_total


def herfindahl_index(obligors: List[Obligor]) -> float:
    """Exposure-based Herfindahl-Hirschman index, a simple concentration
    diagnostic: HHI = sum_i (EAD_i / total_EAD)^2. HHI -> 0 as the pool
    becomes infinitely granular (ASRF assumption); HHI close to 1 means a
    handful of names dominate the portfolio and the ASRF closed form will
    understate risk relative to the simulated finite-pool distribution."""
    eads = np.array([o.ead for o in obligors])
    shares = eads / eads.sum()
    return float(np.sum(shares ** 2))
