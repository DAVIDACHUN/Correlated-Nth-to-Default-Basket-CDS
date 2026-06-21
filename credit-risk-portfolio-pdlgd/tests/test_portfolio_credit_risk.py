import numpy as np

from portfolio_credit_risk import (
    Obligor,
    expected_loss,
    simulate_portfolio_losses,
    var_es_from_losses,
    vasicek_capital,
    portfolio_vasicek_capital,
    herfindahl_index,
)


def make_homogeneous_pool(n: int, pd: float, lgd: float, ead: float):
    return [Obligor(f"obligor_{i}", pd, lgd, ead) for i in range(n)]


def test_expected_loss_matches_hand_calculation():
    obligors = [
        Obligor("A", pd=0.02, lgd=0.45, ead=1_000_000.0),
        Obligor("B", pd=0.05, lgd=0.60, ead=500_000.0),
    ]
    expected = 0.02 * 0.45 * 1_000_000.0 + 0.05 * 0.60 * 500_000.0
    assert np.isclose(expected_loss(obligors), expected)


def test_simulated_el_converges_to_analytic_el_at_zero_correlation():
    # at rho=0 there is still a common factor with weight 0, defaults are
    # independent Bernoulli(pd); large-sample mean loss -> analytic EL.
    obligors = make_homogeneous_pool(500, pd=0.03, lgd=0.5, ead=1.0)
    losses = simulate_portfolio_losses(obligors, rho=0.0, n_sims=20_000, random_state=0)
    assert abs(losses.mean() - expected_loss(obligors)) / expected_loss(obligors) < 0.05


def test_higher_correlation_increases_tail_risk_for_same_el():
    obligors = make_homogeneous_pool(200, pd=0.03, lgd=0.5, ead=1.0)
    low_rho = simulate_portfolio_losses(obligors, rho=0.05, n_sims=30_000, random_state=1)
    high_rho = simulate_portfolio_losses(obligors, rho=0.40, n_sims=30_000, random_state=1)
    var_low, es_low = var_es_from_losses(low_rho, alpha=0.99)
    var_high, es_high = var_es_from_losses(high_rho, alpha=0.99)
    # both have ~same EL (mean), but higher correlation must produce fatter tails
    assert var_high > var_low
    assert es_high > es_low


def test_t_copula_has_fatter_tail_than_gaussian_at_same_rho():
    obligors = make_homogeneous_pool(200, pd=0.03, lgd=0.5, ead=1.0)
    gaussian = simulate_portfolio_losses(obligors, rho=0.2, n_sims=40_000, dist="gaussian", random_state=2)
    t_dist = simulate_portfolio_losses(obligors, rho=0.2, n_sims=40_000, dist="t", dof=4, random_state=2)
    _, es_g = var_es_from_losses(gaussian, alpha=0.995)
    _, es_t = var_es_from_losses(t_dist, alpha=0.995)
    assert es_t > es_g


def test_vasicek_wcdr_exceeds_pd_for_positive_correlation_and_alpha_above_pd():
    el_rate, ul_rate = vasicek_capital(pd=0.02, lgd=0.45, rho=0.15, alpha=0.999)
    assert ul_rate > 0
    assert np.isclose(el_rate, 0.02 * 0.45)


def test_vasicek_capital_zero_at_rho_zero_matches_pd_quantile():
    # at rho=0, WCDR(alpha) = PD exactly regardless of alpha (no systematic risk)
    el_rate, ul_rate = vasicek_capital(pd=0.02, lgd=0.45, rho=1e-9, alpha=0.999)
    assert abs(ul_rate) < 1e-3


def test_portfolio_vasicek_capital_is_additive():
    a = Obligor("A", pd=0.02, lgd=0.45, ead=1_000_000.0)
    b = Obligor("B", pd=0.05, lgd=0.60, ead=500_000.0)
    el_a, ul_a = vasicek_capital(a.pd, a.lgd, rho=0.15, alpha=0.999)
    el_b, ul_b = vasicek_capital(b.pd, b.lgd, rho=0.15, alpha=0.999)
    el_total, ul_total = portfolio_vasicek_capital([a, b], rho=0.15, alpha=0.999)
    assert np.isclose(el_total, el_a * a.ead + el_b * b.ead)
    assert np.isclose(ul_total, ul_a * a.ead + ul_b * b.ead)


def test_herfindahl_index_bounds_and_concentration():
    granular = [Obligor(f"o{i}", 0.02, 0.4, 1.0) for i in range(1000)]
    concentrated = [Obligor("big", 0.02, 0.4, 990.0)] + [Obligor(f"o{i}", 0.02, 0.4, 1.0) for i in range(10)]
    hhi_granular = herfindahl_index(granular)
    hhi_concentrated = herfindahl_index(concentrated)
    assert 0.0 < hhi_granular < hhi_concentrated <= 1.0
