"""
stress_testing.py

Scenario-based stress testing for a multi-asset trading book.

Two valuation modes, combinable in one portfolio:
- Sensitivity-based ("Greeks") stress for linear/quasi-linear exposures:
  P&L = sum_f sensitivity_f * shock_f.
- Full revaluation for nonlinear instruments (vanilla options via
  Black-Scholes), so convexity/vega effects show up correctly under large
  shocks where a linear sensitivity approximation would break down.

Includes a small library of illustrative historical-style and hypothetical
scenarios, and a helper to express stress losses as multiples of a
previously computed VaR/ES figure (see the market-risk-var-es project).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
from scipy.stats import norm


# ----------------------------------------------------------------------------
# Scenario definition
# ----------------------------------------------------------------------------

@dataclass(frozen=True)
class Scenario:
    """
    A scenario is a named set of risk-factor shocks.

    Conventions used by this module's factor names:
      equity_spot   : relative shock, e.g. -0.30 = -30%
      equity_vol    : absolute shock in vol points, e.g. 0.20 = +20 vol pts
      rates         : absolute shock in rate terms, e.g. 0.02 = +200bp
      credit_spread : absolute shock in spread terms, e.g. 0.01 = +100bp
    Linear sensitivities should be expressed as $P&L per unit of these
    shocks; full-revaluation instruments interpret them directly (see
    OptionPosition.pnl).
    """
    name: str
    shocks: Dict[str, float]
    description: str = ""


def standard_scenario_library() -> List[Scenario]:
    """A small, illustrative library of historical-style and hypothetical
    scenarios. Magnitudes are indicative, not calibrated to any specific
    historical print -- treat as stand-ins for the shape of real episodes."""
    return [
        Scenario(
            "2008_gfc_like",
            {"equity_spot": -0.40, "equity_vol": 0.30, "rates": -0.02, "credit_spread": 0.03},
            "Illustrative GFC-style equity crash, vol spike, flight-to-quality "
            "rate rally, credit spread blowout.",
        ),
        Scenario(
            "2020_covid_crash_like",
            {"equity_spot": -0.34, "equity_vol": 0.45, "rates": -0.015, "credit_spread": 0.025},
            "Illustrative COVID-19 crash: sharp equity drawdown, extreme vol "
            "spike, rate cut, credit widening.",
        ),
        Scenario(
            "2022_rate_shock_like",
            {"equity_spot": -0.20, "equity_vol": 0.12, "rates": 0.03, "credit_spread": 0.01},
            "Illustrative 2022-style inflation/rate-hike shock: equity "
            "de-rating, moderate vol rise, sharp rate increase.",
        ),
        Scenario(
            "parallel_equity_minus_10",
            {"equity_spot": -0.10, "equity_vol": 0.05, "rates": 0.0, "credit_spread": 0.0},
            "Hypothetical: -10% equity, modest vol uptick, all else constant.",
        ),
        Scenario(
            "vol_spike_only",
            {"equity_spot": 0.0, "equity_vol": 0.20, "rates": 0.0, "credit_spread": 0.0},
            "Hypothetical: +20 vol points, spot/rates unchanged (pure vega stress).",
        ),
        Scenario(
            "rates_up_200bp",
            {"equity_spot": -0.05, "equity_vol": 0.05, "rates": 0.02, "credit_spread": 0.005},
            "Hypothetical: +200bp parallel rate shock with modest equity/credit spillover.",
        ),
    ]


# ----------------------------------------------------------------------------
# Sensitivity-based ("linear") book
# ----------------------------------------------------------------------------

@dataclass(frozen=True)
class LinearBook:
    """Risk-factor sensitivities: sensitivities[factor] = dP&L / d(shock)."""
    sensitivities: Dict[str, float]

    def pnl(self, scenario: Scenario) -> float:
        return sum(
            self.sensitivities.get(factor, 0.0) * shock
            for factor, shock in scenario.shocks.items()
        )


# ----------------------------------------------------------------------------
# Full-revaluation nonlinear instruments
# ----------------------------------------------------------------------------

def bs_price(S: float, K: float, T: float, r: float, sigma: float, option_type: str = "call") -> float:
    """Black-Scholes price; falls back to intrinsic value at/after expiry."""
    if T <= 0:
        return max(S - K, 0.0) if option_type == "call" else max(K - S, 0.0)
    d1 = (np.log(S / K) + (r + 0.5 * sigma ** 2) * T) / (sigma * np.sqrt(T))
    d2 = d1 - sigma * np.sqrt(T)
    if option_type == "call":
        return S * norm.cdf(d1) - K * np.exp(-r * T) * norm.cdf(d2)
    elif option_type == "put":
        return K * np.exp(-r * T) * norm.cdf(-d2) - S * norm.cdf(-d1)
    else:
        raise ValueError(f"unknown option_type {option_type!r}")


@dataclass(frozen=True)
class OptionPosition:
    """A vanilla option position, stressed by full revaluation."""
    name: str
    S0: float
    K: float
    T: float
    r: float
    sigma: float
    option_type: str  # "call" or "put"
    quantity: float  # positive = long

    def base_price(self) -> float:
        return bs_price(self.S0, self.K, self.T, self.r, self.sigma, self.option_type)

    def reprice(self, spot_shock: float = 0.0, vol_shock: float = 0.0, rate_shock: float = 0.0) -> float:
        S = self.S0 * (1 + spot_shock)
        sigma = max(self.sigma + vol_shock, 1e-6)
        r = self.r + rate_shock
        return bs_price(S, self.K, self.T, r, sigma, self.option_type)

    def pnl(self, scenario: Scenario) -> float:
        new_price = self.reprice(
            spot_shock=scenario.shocks.get("equity_spot", 0.0),
            vol_shock=scenario.shocks.get("equity_vol", 0.0),
            rate_shock=scenario.shocks.get("rates", 0.0),
        )
        return self.quantity * (new_price - self.base_price())


# ----------------------------------------------------------------------------
# Portfolio aggregation and reporting
# ----------------------------------------------------------------------------

@dataclass
class Portfolio:
    linear_book: Optional[LinearBook] = None
    option_positions: List[OptionPosition] = field(default_factory=list)

    def pnl(self, scenario: Scenario) -> float:
        total = 0.0
        if self.linear_book is not None:
            total += self.linear_book.pnl(scenario)
        for position in self.option_positions:
            total += position.pnl(scenario)
        return total

    def pnl_breakdown(self, scenario: Scenario) -> Dict[str, float]:
        breakdown = {}
        if self.linear_book is not None:
            breakdown["linear_book"] = self.linear_book.pnl(scenario)
        for position in self.option_positions:
            breakdown[position.name] = position.pnl(scenario)
        return breakdown


def run_stress_test(portfolio: Portfolio, scenarios: List[Scenario]) -> pd.DataFrame:
    """Run every scenario against the portfolio; returns results sorted
    worst-loss-first."""
    rows = [
        {"scenario": sc.name, "pnl": portfolio.pnl(sc), "description": sc.description}
        for sc in scenarios
    ]
    return pd.DataFrame(rows).sort_values("pnl").reset_index(drop=True)


def compare_to_var_es(stress_results: pd.DataFrame, var: float, es: float) -> pd.DataFrame:
    """Express each scenario's loss as a multiple of a previously computed
    VaR/ES (e.g. from the market-risk-var-es project), to frame stress
    results against the capital the book is already holding."""
    df = stress_results.copy()
    df["loss"] = -df["pnl"]
    df["multiple_of_var"] = df["loss"] / var
    df["multiple_of_es"] = df["loss"] / es
    return df
