import numpy as np

from stress_testing import (
    Scenario,
    LinearBook,
    OptionPosition,
    Portfolio,
    bs_price,
    standard_scenario_library,
    run_stress_test,
    compare_to_var_es,
)


def test_linear_book_pnl_is_sum_of_sensitivity_times_shock():
    book = LinearBook({"equity_spot": 1_000_000.0, "rates": -50_000.0})
    sc = Scenario("test", {"equity_spot": -0.10, "rates": 0.01})
    pnl = book.pnl(sc)
    assert np.isclose(pnl, 1_000_000.0 * -0.10 + -50_000.0 * 0.01)


def test_linear_book_ignores_unmapped_factors():
    book = LinearBook({"equity_spot": 1_000_000.0})
    sc = Scenario("test", {"equity_spot": -0.10, "credit_spread": 0.05})
    assert np.isclose(book.pnl(sc), -100_000.0)


def test_bs_price_call_increases_with_vol():
    p_low = bs_price(100, 100, 1.0, 0.02, 0.15, "call")
    p_high = bs_price(100, 100, 1.0, 0.02, 0.30, "call")
    assert p_high > p_low


def test_bs_price_expiry_is_intrinsic():
    assert np.isclose(bs_price(110, 100, 0.0, 0.02, 0.2, "call"), 10.0)
    assert np.isclose(bs_price(90, 100, 0.0, 0.02, 0.2, "put"), 10.0)


def test_long_call_loses_value_on_spot_crash_alone():
    pos = OptionPosition("call1", S0=100, K=100, T=1.0, r=0.02, sigma=0.20, option_type="call", quantity=1.0)
    sc = Scenario("crash", {"equity_spot": -0.40, "equity_vol": 0.0, "rates": 0.0})
    assert pos.pnl(sc) < 0


def test_long_option_gains_value_on_pure_vol_spike():
    call = OptionPosition("call1", S0=100, K=100, T=1.0, r=0.02, sigma=0.20, option_type="call", quantity=1.0)
    put = OptionPosition("put1", S0=100, K=100, T=1.0, r=0.02, sigma=0.20, option_type="put", quantity=1.0)
    sc = Scenario("vol_spike", {"equity_spot": 0.0, "equity_vol": 0.20, "rates": 0.0})
    assert call.pnl(sc) > 0
    assert put.pnl(sc) > 0


def test_portfolio_pnl_aggregates_linear_and_options():
    book = LinearBook({"equity_spot": 500_000.0})
    call = OptionPosition("call1", S0=100, K=100, T=1.0, r=0.02, sigma=0.20, option_type="call", quantity=1000.0)
    portfolio = Portfolio(linear_book=book, option_positions=[call])
    sc = Scenario("test", {"equity_spot": -0.10, "equity_vol": 0.0, "rates": 0.0})
    expected = book.pnl(sc) + call.pnl(sc)
    assert np.isclose(portfolio.pnl(sc), expected)


def test_standard_scenario_library_well_formed():
    scenarios = standard_scenario_library()
    assert len(scenarios) >= 5
    names = {sc.name for sc in scenarios}
    assert len(names) == len(scenarios)  # unique names
    for sc in scenarios:
        assert "equity_spot" in sc.shocks
        assert sc.description


def test_run_stress_test_sorted_worst_first():
    book = LinearBook({"equity_spot": 1_000_000.0, "equity_vol": 0.0, "rates": 0.0, "credit_spread": 0.0})
    portfolio = Portfolio(linear_book=book)
    scenarios = standard_scenario_library()
    results = run_stress_test(portfolio, scenarios)
    assert list(results["pnl"]) == sorted(results["pnl"])
    assert set(results["scenario"]) == {sc.name for sc in scenarios}


def test_compare_to_var_es_multiples():
    book = LinearBook({"equity_spot": 1_000_000.0})
    portfolio = Portfolio(linear_book=book)
    scenarios = [Scenario("loss_scenario", {"equity_spot": -0.10})]
    results = run_stress_test(portfolio, scenarios)
    compared = compare_to_var_es(results, var=50_000.0, es=70_000.0)
    assert np.isclose(compared.loc[0, "loss"], 100_000.0)
    assert np.isclose(compared.loc[0, "multiple_of_var"], 2.0)
    assert np.isclose(compared.loc[0, "multiple_of_es"], 100_000.0 / 70_000.0)
