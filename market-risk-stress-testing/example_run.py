"""
Worked example: a mixed book (linear equity/rates/credit exposure plus a
convex options overlay) run through the standard scenario library, then
compared against a previously computed VaR/ES figure to see how stress
losses stack up against held capital.
"""
from __future__ import annotations

from stress_testing import (
    LinearBook,
    OptionPosition,
    Portfolio,
    standard_scenario_library,
    run_stress_test,
    compare_to_var_es,
)


def build_book() -> Portfolio:
    linear_book = LinearBook(
        sensitivities={
            "equity_spot": 8_000_000.0,    # $8mm of net long equity-linear exposure
            "rates": -3_000_000.0,         # short duration: P&L per 100bp move
            "credit_spread": -1_500_000.0,  # short credit exposure: P&L per 100bp widening
        }
    )
    # A long call overlay -- a partial downside hedge that should add
    # convexity (positive vega, positive in spot-down/vol-up scenarios).
    hedge_put = OptionPosition(
        name="downside_hedge_put",
        S0=100.0, K=90.0, T=0.5, r=0.03, sigma=0.22,
        option_type="put", quantity=50_000.0,
    )
    return Portfolio(linear_book=linear_book, option_positions=[hedge_put])


def main() -> None:
    portfolio = build_book()
    scenarios = standard_scenario_library()

    print("=" * 78)
    print("Stress test results (worst loss first)")
    print("=" * 78)
    results = run_stress_test(portfolio, scenarios)
    for _, row in results.iterrows():
        print(f"{row['scenario']:<28} P&L = {row['pnl']:>14,.0f}   {row['description']}")

    # Suppose a prior VaR/ES run (see ../market-risk-var-es) produced these
    # capital figures for this book at the 99% / 1-day level, scaled here to
    # an illustrative stress horizon for comparison purposes only.
    illustrative_var = 1_200_000.0
    illustrative_es = 1_650_000.0

    print()
    print("=" * 78)
    print(f"Stress losses as multiples of VaR={illustrative_var:,.0f} / ES={illustrative_es:,.0f}")
    print("=" * 78)
    compared = compare_to_var_es(results, illustrative_var, illustrative_es)
    for _, row in compared.iterrows():
        print(f"{row['scenario']:<28} loss={row['loss']:>14,.0f}   "
              f"{row['multiple_of_var']:5.2f}x VaR   {row['multiple_of_es']:5.2f}x ES")

    print()
    worst = results.iloc[0]
    print(f"Worst scenario: {worst['scenario']} (P&L={worst['pnl']:,.0f})")
    print("P&L breakdown for worst scenario:")
    worst_scenario = next(sc for sc in scenarios if sc.name == worst["scenario"])
    for component, pnl in portfolio.pnl_breakdown(worst_scenario).items():
        print(f"  {component:<24} {pnl:>14,.0f}")


if __name__ == "__main__":
    main()
