"""
Worked example: a netting set against a single counterparty containing two
FX forwards (one long, one short, different maturities and strikes) and a
long equity call option. We compute the netted exposure profile (EE, PFE,
EPE), compare it against the gross (no-netting) exposure to quantify the
netting benefit, bootstrap counterparty and own hazard curves from
CDS-style par spreads, and compute unilateral CVA and bilateral CVA.
"""
from __future__ import annotations

import numpy as np

from cva_pfe import (
    bootstrap_hazard_curve,
    simulate_joint_gbm,
    FXForward,
    EquityCallOption,
    NettingSet,
    compute_exposure_profile,
    compute_cva,
    compute_dva,
)


def main() -> None:
    time_grid = np.linspace(3 / 12, 5.0, 20)  # quarterly-ish grid out to 5y
    n_paths = 50_000

    fx_paths, eq_paths = simulate_joint_gbm(
        s0_fx=1.10, s0_eq=100.0,
        mu_fx=0.0, mu_eq=0.0,        # risk-neutral drift assumption for exposure simulation
        sigma_fx=0.10, sigma_eq=0.22,
        rho=0.25,
        time_grid=time_grid, n_paths=n_paths, random_state=42,
    )

    long_fwd = FXForward(notional=10_000_000.0, strike=1.12, maturity=5.0, r_dom=0.04, r_for=0.02)
    short_fwd = FXForward(notional=-6_000_000.0, strike=1.08, maturity=3.0, r_dom=0.04, r_for=0.02)
    call = EquityCallOption(quantity=8_000.0, strike=100.0, maturity=5.0, r=0.04, sigma=0.22)
    netting_set = NettingSet(fx_forwards=[long_fwd, short_fwd], equity_options=[call])

    profile = compute_exposure_profile(netting_set, fx_paths, eq_paths, time_grid, pfe_quantile=0.95)

    print("=" * 78)
    print("Exposure profile (netted vs gross)")
    print("=" * 78)
    print(f"{'t':>6} {'EE (netted)':>14} {'PFE 95%':>14} {'EE (gross)':>14}")
    for i, t in enumerate(time_grid):
        print(f"{t:6.2f} {profile.ee[i]:14,.0f} {profile.pfe[i]:14,.0f} {profile.gross_ee[i]:14,.0f}")

    print(f"\nEPE (netted) : {profile.epe:,.0f}")
    print(f"EPE (gross)  : {profile.gross_epe:,.0f}")
    netting_benefit = 1 - profile.epe / profile.gross_epe
    print(f"Netting benefit on EPE: {netting_benefit:.1%}")

    print()
    print("=" * 78)
    print("Counterparty and own hazard curves (bootstrapped from CDS par spreads)")
    print("=" * 78)
    counterparty_curve = bootstrap_hazard_curve(
        maturities=np.array([1.0, 3.0, 5.0, 7.0]),
        spreads_bps=np.array([90.0, 140.0, 180.0, 210.0]),
        r=0.04, recovery=0.40,
    )
    own_curve = bootstrap_hazard_curve(
        maturities=np.array([1.0, 3.0, 5.0, 7.0]),
        spreads_bps=np.array([50.0, 75.0, 95.0, 115.0]),
        r=0.04, recovery=0.40,
    )
    print("Counterparty hazard rates by segment:", np.round(counterparty_curve.hazard, 4))
    print("Own hazard rates by segment         :", np.round(own_curve.hazard, 4))

    cva = compute_cva(profile, counterparty_curve, recovery=0.40, r_discount=0.04)
    dva = compute_dva(profile, own_curve, recovery_own=0.40, r_discount=0.04)
    bilateral_cva = cva - dva

    print()
    print("=" * 78)
    print("Credit valuation adjustment")
    print("=" * 78)
    print(f"Unilateral CVA : {cva:>12,.0f}")
    print(f"DVA            : {dva:>12,.0f}")
    print(f"Bilateral CVA  : {bilateral_cva:>12,.0f}  (= CVA - DVA)")

    # Sensitivity: what would CVA be if we ran the two FX forwards on a
    # separate netting set each, i.e. no netting at all?
    long_only_set = NettingSet(fx_forwards=[long_fwd], equity_options=[])
    short_only_set = NettingSet(fx_forwards=[short_fwd], equity_options=[])
    call_only_set = NettingSet(fx_forwards=[], equity_options=[call])
    cva_no_netting = 0.0
    for sub_set in (long_only_set, short_only_set, call_only_set):
        sub_profile = compute_exposure_profile(sub_set, fx_paths, eq_paths, time_grid)
        cva_no_netting += compute_cva(sub_profile, counterparty_curve, recovery=0.40, r_discount=0.04)

    print(f"\nCVA with full netting   : {cva:,.0f}")
    print(f"CVA with no netting     : {cva_no_netting:,.0f}")
    print(f"CVA netting benefit     : {1 - cva / cva_no_netting:.1%}")


if __name__ == "__main__":
    main()
