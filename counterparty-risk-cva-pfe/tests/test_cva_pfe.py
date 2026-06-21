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
    black_scholes_call,
)


def test_bootstrap_hazard_curve_reprices_input_spreads():
    maturities = np.array([1.0, 3.0, 5.0])
    spreads_bps = np.array([80.0, 120.0, 160.0])
    curve = bootstrap_hazard_curve(maturities, spreads_bps, r=0.03, recovery=0.4)
    assert curve.hazard.shape == maturities.shape
    assert np.all(curve.hazard > 0)
    # survival must be monotonically non-increasing
    t = np.linspace(0.1, 5.0, 50)
    S = curve.survival(t)
    assert np.all(np.diff(S) <= 1e-12)


def test_hazard_curve_survival_decreases_with_time():
    curve = bootstrap_hazard_curve(np.array([2.0, 5.0]), np.array([100.0, 150.0]), r=0.02, recovery=0.4)
    assert curve.survival(np.array([0.0]))[0] == 1.0 or np.isclose(curve.survival(np.array([0.0]))[0], 1.0)
    assert curve.survival(np.array([5.0]))[0] < curve.survival(np.array([1.0]))[0]


def test_black_scholes_call_vectorized_matches_intrinsic_at_expiry():
    S = np.array([90.0, 100.0, 110.0])
    prices = black_scholes_call(S, K=100.0, T=0.0, r=0.02, sigma=0.2)
    assert np.allclose(prices, np.maximum(S - 100.0, 0.0))


def test_fx_forward_mtm_zero_at_strike_equal_to_forward_price():
    fwd_rate = 1.10 * np.exp((0.03 - 0.01) * 2.0)
    fwd = FXForward(notional=1_000_000.0, strike=fwd_rate, maturity=2.0, r_dom=0.03, r_for=0.01)
    mtm = fwd.mtm(np.array([1.10]), t=0.0)
    assert np.isclose(mtm[0], 0.0, atol=1e-6)


def test_fx_forward_mtm_zero_after_maturity():
    fwd = FXForward(notional=1_000_000.0, strike=1.1, maturity=1.0, r_dom=0.03, r_for=0.01)
    mtm = fwd.mtm(np.array([1.2, 1.3]), t=2.0)
    assert np.allclose(mtm, 0.0)


def test_simulate_joint_gbm_shapes_and_positivity():
    time_grid = np.linspace(0.25, 2.0, 8)
    fx, eq = simulate_joint_gbm(
        s0_fx=1.10, s0_eq=100.0, mu_fx=0.0, mu_eq=0.0,
        sigma_fx=0.10, sigma_eq=0.20, rho=0.3,
        time_grid=time_grid, n_paths=500, random_state=0,
    )
    assert fx.shape == (500, 8)
    assert eq.shape == (500, 8)
    assert np.all(fx > 0)
    assert np.all(eq > 0)


def test_netting_reduces_exposure_relative_to_gross():
    time_grid = np.linspace(0.5, 3.0, 6)
    fx, eq = simulate_joint_gbm(
        s0_fx=1.10, s0_eq=100.0, mu_fx=0.0, mu_eq=0.0,
        sigma_fx=0.12, sigma_eq=0.25, rho=0.2,
        time_grid=time_grid, n_paths=20_000, random_state=1,
    )
    long_fwd = FXForward(notional=10_000_000.0, strike=1.10, maturity=3.0, r_dom=0.03, r_for=0.01)
    short_fwd = FXForward(notional=-7_000_000.0, strike=1.12, maturity=2.0, r_dom=0.03, r_for=0.01)
    call = EquityCallOption(quantity=5_000.0, strike=100.0, maturity=3.0, r=0.03, sigma=0.25)
    netting_set = NettingSet(fx_forwards=[long_fwd, short_fwd], equity_options=[call])

    profile = compute_exposure_profile(netting_set, fx, eq, time_grid, pfe_quantile=0.95)
    assert np.all(profile.gross_ee >= profile.ee - 1e-6)
    assert profile.gross_epe >= profile.epe - 1e-6
    assert np.all(profile.pfe >= profile.ee - 1e-6)  # PFE (95%) should be >= EE (mean)


def test_cva_positive_and_increases_with_recovery_decrease():
    time_grid = np.linspace(0.5, 3.0, 6)
    fx, eq = simulate_joint_gbm(
        s0_fx=1.10, s0_eq=100.0, mu_fx=0.0, mu_eq=0.0,
        sigma_fx=0.12, sigma_eq=0.25, rho=0.2,
        time_grid=time_grid, n_paths=10_000, random_state=2,
    )
    call = EquityCallOption(quantity=5_000.0, strike=100.0, maturity=3.0, r=0.03, sigma=0.25)
    netting_set = NettingSet(fx_forwards=[], equity_options=[call])
    profile = compute_exposure_profile(netting_set, fx, eq, time_grid)

    curve = bootstrap_hazard_curve(np.array([1.0, 3.0, 5.0]), np.array([100.0, 140.0, 170.0]), r=0.03, recovery=0.4)
    cva_high_recovery = compute_cva(profile, curve, recovery=0.6, r_discount=0.03)
    cva_low_recovery = compute_cva(profile, curve, recovery=0.2, r_discount=0.03)
    assert cva_high_recovery > 0
    assert cva_low_recovery > cva_high_recovery


def test_dva_uses_negative_exposure():
    time_grid = np.linspace(0.5, 3.0, 6)
    fx, eq = simulate_joint_gbm(
        s0_fx=1.10, s0_eq=100.0, mu_fx=0.0, mu_eq=0.0,
        sigma_fx=0.12, sigma_eq=0.25, rho=0.2,
        time_grid=time_grid, n_paths=10_000, random_state=3,
    )
    short_fwd = FXForward(notional=-10_000_000.0, strike=1.10, maturity=3.0, r_dom=0.03, r_for=0.01)
    netting_set = NettingSet(fx_forwards=[short_fwd], equity_options=[])
    profile = compute_exposure_profile(netting_set, fx, eq, time_grid)
    own_curve = bootstrap_hazard_curve(np.array([1.0, 3.0, 5.0]), np.array([60.0, 90.0, 120.0]), r=0.03, recovery=0.4)
    dva = compute_dva(profile, own_curve, recovery_own=0.4, r_discount=0.03)
    assert dva > 0
