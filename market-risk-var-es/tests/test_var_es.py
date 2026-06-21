import numpy as np

from var_es import (
    parametric_var_es,
    parametric_var_es_portfolio,
    historical_var_es,
    monte_carlo_var_es,
    kupiec_pof_test,
    christoffersen_test,
    basel_traffic_light,
    rolling_historical_var_backtest,
)


def test_parametric_normal_var_es_ordering():
    var, es = parametric_var_es(mu=0.0, sigma=1.0, alpha=0.99, dist="normal")
    assert var > 0
    assert es > var  # ES is always >= VaR for a coherent risk measure


def test_parametric_t_var_es_fatter_tail_than_normal():
    var_n, es_n = parametric_var_es(mu=0.0, sigma=1.0, alpha=0.99, dist="normal")
    var_t, es_t = parametric_var_es(mu=0.0, sigma=1.0, alpha=0.99, dist="t", dof=4)
    assert var_t > var_n
    assert es_t > es_n


def test_parametric_var_es_portfolio_matches_scalar_case():
    weights = np.array([1.0])
    mean_returns = np.array([0.0])
    cov = np.array([[1.0]])
    var_p, es_p = parametric_var_es_portfolio(weights, mean_returns, cov, alpha=0.99)
    var_s, es_s = parametric_var_es(0.0, 1.0, 0.99)
    assert np.isclose(var_p, var_s)
    assert np.isclose(es_p, es_s)


def test_historical_var_es_known_sample():
    pnl = np.arange(1, 101).astype(float) - 50.5  # symmetric P&L sample
    var, es = historical_var_es(pnl, alpha=0.95)
    assert var > 0
    assert es >= var


def test_monte_carlo_var_es_converges_to_parametric_normal():
    weights = np.array([0.6, 0.4])
    mean_returns = np.array([0.0, 0.0])
    cov = np.array([[1.0, 0.2], [0.2, 1.0]])
    var_mc, es_mc, pnl = monte_carlo_var_es(
        weights, mean_returns, cov, alpha=0.99, n_sims=200_000, random_state=0
    )
    var_p, es_p = parametric_var_es_portfolio(weights, mean_returns, cov, alpha=0.99)
    assert abs(var_mc - var_p) / var_p < 0.05
    assert abs(es_mc - es_p) / es_p < 0.07


def test_kupiec_accepts_correctly_calibrated_model():
    rng = np.random.default_rng(1)
    n = 2000
    breaches = (rng.random(n) < 0.01).astype(int)
    result = kupiec_pof_test(breaches, alpha=0.99)
    assert result.n_obs == n
    assert result.p_value > 0.05  # should not reject a correctly calibrated model


def test_kupiec_rejects_badly_miscalibrated_model():
    rng = np.random.default_rng(2)
    n = 2000
    breaches = (rng.random(n) < 0.08).astype(int)  # way more breaches than 1%
    result = kupiec_pof_test(breaches, alpha=0.99)
    assert result.p_value < 0.05


def test_christoffersen_detects_clustering():
    # construct a deliberately clustered breach sequence: bursts of breaches
    n = 1000
    breaches = np.zeros(n, dtype=int)
    breaches[100:110] = 1
    breaches[500:510] = 1
    result = christoffersen_test(breaches, alpha=0.99)
    assert result.lr_ind > 0
    assert 0.0 <= result.p_value_ind <= 1.0


def test_basel_traffic_light_zones():
    n_obs = 250
    assert basel_traffic_light(0, n_obs) == "green"
    assert basel_traffic_light(4, n_obs) == "green"
    assert basel_traffic_light(6, n_obs) == "yellow"
    assert basel_traffic_light(15, n_obs) == "red"


def test_rolling_backtest_output_shapes():
    rng = np.random.default_rng(3)
    pnl = rng.standard_normal(600)
    var_forecasts, breaches = rolling_historical_var_backtest(pnl, alpha=0.99, window=250)
    assert len(var_forecasts) == len(breaches) == 600 - 250
    assert set(np.unique(breaches)).issubset({0, 1})
