"""
cva_pfe.py

Counterparty credit risk for a netting set of FX forwards and an equity
option:
- correlated GBM simulation of the underlyings,
- netted Expected Exposure / Potential Future Exposure / Expected Positive
  Exposure profiles, with a gross (no-netting) comparator to quantify the
  netting benefit,
- a piecewise-constant hazard-curve bootstrap from CDS-style par spreads
  (same method as the basket CDS project, reimplemented standalone here),
- unilateral CVA and bilateral CVA (CVA - DVA).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional, Tuple

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import brentq
from scipy.stats import norm

Array = NDArray[np.float64]


# ----------------------------------------------------------------------------
# Hazard curve bootstrap (single name, from CDS-style par spreads)
# ----------------------------------------------------------------------------

@dataclass(frozen=True)
class HazardCurve:
    seg_end: Array
    hazard: Array

    def cumulative_hazard(self, times: Array) -> Array:
        times = np.asarray(times, dtype=float)
        seg_end, hazard = self.seg_end, self.hazard
        seg_start = np.concatenate([[0.0], seg_end[:-1]])
        seg_H_end = np.cumsum(hazard * (seg_end - seg_start))
        idx = np.searchsorted(seg_end, times, side="right")
        H = np.zeros_like(times)
        in_range = idx > 0
        k = idx[in_range] - 1
        H_prev = np.where(k > 0, seg_H_end[k - 1], 0.0)
        H[in_range] = H_prev + hazard[k] * (times[in_range] - seg_start[k])
        beyond = idx == len(seg_end)
        if np.any(beyond):
            H[beyond] = seg_H_end[-1] + hazard[-1] * (times[beyond] - seg_end[-1])
        return H

    def survival(self, times: Array) -> Array:
        return np.exp(-self.cumulative_hazard(times))


def discount_factors_flat(r: float, times: Array) -> Array:
    return np.exp(-r * np.asarray(times, dtype=float))


def _cds_par_spread(S: Array, pay_times: Array, df: Array, recovery: float) -> float:
    dt = np.diff(np.concatenate([[0.0], pay_times]))
    S_prev = np.concatenate([[1.0], S[:-1]])
    protection = (1.0 - recovery) * np.sum(df * (S_prev - S))
    premium = np.sum(df * dt * S) + np.sum(df * 0.5 * dt * (S_prev - S))  # accrued-on-default
    return protection / premium


def bootstrap_hazard_curve(
    maturities: Array, spreads_bps: Array, r: float, recovery: float, pay_freq: int = 4
) -> HazardCurve:
    """Bootstrap a piecewise-constant hazard curve matching CDS par spreads
    one maturity at a time, holding previously-bootstrapped segments fixed."""
    maturities = np.asarray(maturities, dtype=float)
    spreads = np.asarray(spreads_bps, dtype=float) * 1e-4
    seg_end = maturities.copy()
    hazard = np.zeros_like(seg_end)
    dt_pay = 1.0 / pay_freq
    pay_grid = np.arange(dt_pay, maturities[-1] + 1e-9, dt_pay)

    for k, (Tk, sk) in enumerate(zip(maturities, spreads)):
        pay_times = pay_grid[pay_grid <= Tk + 1e-9]
        df = discount_factors_flat(r, pay_times)

        def objective(lam, k=k, pay_times=pay_times, df=df, sk=sk):
            trial = hazard.copy()
            trial[k] = lam
            curve = HazardCurve(seg_end[: k + 1], trial[: k + 1])
            S = curve.survival(pay_times)
            return _cds_par_spread(S, pay_times, df, recovery) - sk

        lo, hi = 1e-8, 5.0
        f_lo, f_hi = objective(lo), objective(hi)
        while f_lo * f_hi > 0 and hi < 200:
            hi *= 2.0
            f_hi = objective(hi)
        hazard[k] = brentq(objective, lo, hi, maxiter=200)

    return HazardCurve(seg_end, hazard)


# ----------------------------------------------------------------------------
# Underlyings: correlated GBM simulation
# ----------------------------------------------------------------------------

def simulate_joint_gbm(
    s0_fx: float, s0_eq: float,
    mu_fx: float, mu_eq: float,
    sigma_fx: float, sigma_eq: float,
    rho: float,
    time_grid: Array,
    n_paths: int,
    random_state: Optional[int] = None,
) -> Tuple[Array, Array]:
    """Correlated GBM paths for an FX rate and an equity index on a shared
    time grid. Returns (fx_paths, eq_paths), each shape (n_paths, len(time_grid))."""
    rng = np.random.default_rng(random_state)
    time_grid = np.asarray(time_grid, dtype=float)
    n_steps = len(time_grid)
    dt = np.diff(np.concatenate([[0.0], time_grid]))
    chol = np.array([[1.0, 0.0], [rho, np.sqrt(max(1 - rho ** 2, 0.0))]])

    fx = np.empty((n_paths, n_steps))
    eq = np.empty((n_paths, n_steps))
    fx_prev = np.full(n_paths, s0_fx)
    eq_prev = np.full(n_paths, s0_eq)
    for i in range(n_steps):
        z = rng.standard_normal((n_paths, 2)) @ chol.T
        fx_curr = fx_prev * np.exp((mu_fx - 0.5 * sigma_fx ** 2) * dt[i] + sigma_fx * np.sqrt(dt[i]) * z[:, 0])
        eq_curr = eq_prev * np.exp((mu_eq - 0.5 * sigma_eq ** 2) * dt[i] + sigma_eq * np.sqrt(dt[i]) * z[:, 1])
        fx[:, i], eq[:, i] = fx_curr, eq_curr
        fx_prev, eq_prev = fx_curr, eq_curr
    return fx, eq


# ----------------------------------------------------------------------------
# Trades
# ----------------------------------------------------------------------------

def black_scholes_call(S: Array, K: float, T: float, r: float, sigma: float) -> Array:
    S = np.asarray(S, dtype=float)
    if T <= 1e-12:
        return np.maximum(S - K, 0.0)
    d1 = (np.log(S / K) + (r + 0.5 * sigma ** 2) * T) / (sigma * np.sqrt(T))
    d2 = d1 - sigma * np.sqrt(T)
    return S * norm.cdf(d1) - K * np.exp(-r * T) * norm.cdf(d2)


@dataclass(frozen=True)
class FXForward:
    """Forward to buy (notional > 0) or sell (notional < 0) the foreign
    currency at `strike`, maturing at `maturity`."""
    notional: float
    strike: float
    maturity: float
    r_dom: float
    r_for: float

    def mtm(self, spot: Array, t: float) -> Array:
        spot = np.asarray(spot, dtype=float)
        if t > self.maturity + 1e-12:
            return np.zeros_like(spot)
        tau = self.maturity - t
        fwd = spot * np.exp((self.r_dom - self.r_for) * tau)
        df_dom = np.exp(-self.r_dom * tau)
        return self.notional * (fwd - self.strike) * df_dom


@dataclass(frozen=True)
class EquityCallOption:
    quantity: float
    strike: float
    maturity: float
    r: float
    sigma: float

    def mtm(self, spot: Array, t: float) -> Array:
        spot = np.asarray(spot, dtype=float)
        if t > self.maturity + 1e-12:
            return np.zeros_like(spot)
        tau = self.maturity - t
        return self.quantity * black_scholes_call(spot, self.strike, tau, self.r, self.sigma)


@dataclass
class NettingSet:
    fx_forwards: List[FXForward]
    equity_options: List[EquityCallOption]

    def mtm(self, fx_spot: Array, eq_spot: Array, t: float) -> Array:
        total = np.zeros_like(fx_spot, dtype=float)
        for fwd in self.fx_forwards:
            total = total + fwd.mtm(fx_spot, t)
        for opt in self.equity_options:
            total = total + opt.mtm(eq_spot, t)
        return total

    def gross_positive_mtm(self, fx_spot: Array, eq_spot: Array, t: float) -> Array:
        """Sum of each trade's OWN positive exposure -- the 'no netting'
        comparator. Always >= the netted positive exposure."""
        total = np.zeros_like(fx_spot, dtype=float)
        for fwd in self.fx_forwards:
            total = total + np.maximum(fwd.mtm(fx_spot, t), 0.0)
        for opt in self.equity_options:
            total = total + np.maximum(opt.mtm(eq_spot, t), 0.0)
        return total


# ----------------------------------------------------------------------------
# Exposure profile, CVA, DVA
# ----------------------------------------------------------------------------

@dataclass(frozen=True)
class ExposureProfile:
    time_grid: Array
    ee: Array            # netted expected positive exposure
    ene: Array           # netted expected negative exposure (for DVA)
    pfe: Array           # netted positive exposure at pfe_quantile
    gross_ee: Array      # expected positive exposure with no netting
    epe: float           # time-weighted average of ee
    gross_epe: float      # time-weighted average of gross_ee


def compute_exposure_profile(
    netting_set: NettingSet, fx_paths: Array, eq_paths: Array, time_grid: Array, pfe_quantile: float = 0.95
) -> ExposureProfile:
    time_grid = np.asarray(time_grid, dtype=float)
    n_steps = len(time_grid)
    ee = np.zeros(n_steps)
    ene = np.zeros(n_steps)
    pfe = np.zeros(n_steps)
    gross_ee = np.zeros(n_steps)

    for i, t in enumerate(time_grid):
        v = netting_set.mtm(fx_paths[:, i], eq_paths[:, i], t)
        exposure = np.maximum(v, 0.0)
        neg_exposure = np.maximum(-v, 0.0)
        ee[i] = exposure.mean()
        ene[i] = neg_exposure.mean()
        pfe[i] = np.quantile(exposure, pfe_quantile)
        gross_ee[i] = netting_set.gross_positive_mtm(fx_paths[:, i], eq_paths[:, i], t).mean()

    horizon = time_grid[-1] - time_grid[0]
    epe = float(np.trapezoid(ee, time_grid) / horizon)
    gross_epe = float(np.trapezoid(gross_ee, time_grid) / horizon)
    return ExposureProfile(time_grid, ee, ene, pfe, gross_ee, epe, gross_epe)


def compute_cva(exposure_profile: ExposureProfile, counterparty_survival: HazardCurve, recovery: float, r_discount: float) -> float:
    """Unilateral CVA = (1-R) * sum_i EE(t_i) * [S(t_{i-1}) - S(t_i)] * DF(t_i)."""
    t = exposure_profile.time_grid
    S = counterparty_survival.survival(t)
    S_prev = np.concatenate([[1.0], S[:-1]])
    df = discount_factors_flat(r_discount, t)
    return float((1.0 - recovery) * np.sum(exposure_profile.ee * (S_prev - S) * df))


def compute_dva(exposure_profile: ExposureProfile, own_survival: HazardCurve, recovery_own: float, r_discount: float) -> float:
    """DVA = (1-R_own) * sum_i ENE(t_i) * [S_own(t_{i-1}) - S_own(t_i)] * DF(t_i)."""
    t = exposure_profile.time_grid
    S = own_survival.survival(t)
    S_prev = np.concatenate([[1.0], S[:-1]])
    df = discount_factors_flat(r_discount, t)
    return float((1.0 - recovery_own) * np.sum(exposure_profile.ene * (S_prev - S) * df))
