"""
Worked example: a 50-obligor commercial loan book with one large
concentrated exposure, compared two ways --
  (a) Monte Carlo single-factor copula simulation (captures the finite-pool
      concentration effect from the one large name), and
  (b) the Basel ASRF / Vasicek closed-form capital formula (assumes an
      infinitely granular pool, so it CANNOT see concentration risk).
The gap between the two is exactly the "name concentration" capital add-on
that real IRB frameworks patch in separately (granularity adjustment).
"""
from __future__ import annotations

import numpy as np

from portfolio_credit_risk import (
    Obligor,
    expected_loss,
    simulate_portfolio_losses,
    var_es_from_losses,
    portfolio_vasicek_capital,
    herfindahl_index,
)


def build_loan_book(seed: int = 7):
    rng = np.random.default_rng(seed)
    obligors = []
    # one large, lower-grade concentrated exposure
    obligors.append(Obligor("BigCo_Term_Loan", pd=0.04, lgd=0.55, ead=25_000_000.0))
    # 49 smaller, granular exposures
    for i in range(49):
        pd = float(rng.uniform(0.01, 0.06))
        lgd = float(rng.uniform(0.35, 0.55))
        ead = float(rng.uniform(0.5e6, 3.0e6))
        obligors.append(Obligor(f"Borrower_{i:02d}", pd, lgd, ead))
    return obligors


def main() -> None:
    obligors = build_loan_book()
    total_ead = sum(o.ead for o in obligors)
    rho = 0.15
    alpha = 0.999  # Basel IRB confidence level

    print("=" * 78)
    print("Portfolio composition")
    print("=" * 78)
    print(f"Obligors        : {len(obligors)}")
    print(f"Total EAD       : {total_ead:,.0f}")
    print(f"Herfindahl (HHI): {herfindahl_index(obligors):.4f}  "
          f"(1/n for n equal-sized names = {1/len(obligors):.4f})")

    el = expected_loss(obligors)
    print(f"Expected loss   : {el:,.0f}  ({el/total_ead:.3%} of EAD)")

    print()
    print("=" * 78)
    print(f"Capital comparison at alpha={alpha:.1%}, single-factor rho={rho}")
    print("=" * 78)

    el_asrf, ul_asrf = portfolio_vasicek_capital(obligors, rho, alpha)
    print(f"ASRF / Vasicek closed-form UL capital (infinitely granular pool): {ul_asrf:,.0f}")

    losses_gaussian = simulate_portfolio_losses(obligors, rho, n_sims=200_000, dist="gaussian", random_state=0)
    var_mc, es_mc = var_es_from_losses(losses_gaussian, alpha)
    ul_mc = var_mc - el
    print(f"Monte Carlo (finite pool) VaR-based UL capital                  : {ul_mc:,.0f}")
    print(f"Monte Carlo (finite pool) ES                                    : {es_mc:,.0f}")

    gap = ul_mc - ul_asrf
    print(f"\nConcentration gap (MC - ASRF)                                    : {gap:,.0f} "
          f"({gap/ul_asrf:+.1%} vs ASRF)")
    print("-> the ASRF formula assumes the pool is infinitely granular and the")
    print("   systematic factor is the only source of correlated risk; it cannot")
    print("   see that one $25mm name is ~quarter of total EAD. The Monte Carlo")
    print("   loss distribution does see it, which is why it asks for more capital.")

    print()
    print("=" * 78)
    print("Sensitivity to systematic correlation rho (Monte Carlo)")
    print("=" * 78)
    for test_rho in (0.05, 0.15, 0.30, 0.50):
        losses = simulate_portfolio_losses(obligors, test_rho, n_sims=100_000, dist="gaussian", random_state=1)
        var_t, es_t = var_es_from_losses(losses, alpha)
        print(f"rho={test_rho:.2f}  VaR={var_t:>14,.0f}  ES={es_t:>14,.0f}")


if __name__ == "__main__":
    main()
