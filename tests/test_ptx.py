"""Balances, equilibrium, pinch, cost and dispatch on cases with known answers."""
import numpy as np
import pytest

from ptx import dispatch, pinch, process, tea


def test_reaction_enthalpy_matches_textbook_standard_enthalpies():
    # CO2 + 3 H2 -> CH3OH(g) + H2O(g): -201.0 - 241.8 + 393.5 = -49.3 kJ/mol from standard enthalpies of formation
    h = process.reaction_enthalpy(298.15)
    assert h["methanol"] / 1000 == pytest.approx(-49.3, abs=0.5)
    assert h["rwgs"] / 1000 == pytest.approx(41.2, abs=0.5)           # -110.5 - 241.8 + 393.5


def test_lhv_of_liquid_methanol_is_about_19_9_mj_per_kg():
    assert process.lhv_methanol_liquid_kj_per_kmol() / process.MW["CH3OH"] / 1000 == pytest.approx(19.9, abs=0.2)


def test_equilibrium_conserves_elements_and_methanol_falls_with_temperature():
    n = np.array([1.0, 3.0, 0.0, 0.0, 0.0])
    lo = process.equilibrium(n, 503.15, 70.0)
    hi = process.equilibrium(n, 553.15, 70.0)
    for k in range(3):
        a = lambda v: sum(x * process.ATOMS[s][k] for s, x in zip(process.SPECIES, v))
        assert a(lo) == pytest.approx(a(n), rel=1e-9) and a(hi) == pytest.approx(a(n), rel=1e-9)
    assert lo[process.SPECIES.index("CH3OH")] > hi[process.SPECIES.index("CH3OH")]
    assert process.equilibrium(n, 523.15, 70.0)[2] > process.equilibrium(n, 523.15, 30.0)[2]     # pressure favours methanol


def test_loop_closes_all_element_balances_and_converges():
    res = process.loop(process.Plant())
    assert max(abs(v) for v in process.element_balance(res).values()) < 1e-8
    assert res["iterations"] < 2000
    # less purge keeps more carbon in the loop and so more methanol
    a = process.balances(process.Plant(purge=0.01))["methanol_per_kmol_co2"]
    b = process.balances(process.Plant(purge=0.05))["methanol_per_kmol_co2"]
    assert a > b


def test_balances_are_close_to_stoichiometry():
    b = process.balances()
    assert 1.374 <= b["co2_t_per_t"] <= 1.55            # stoichiometric 1.374 t CO2 per t methanol
    assert 188.8 <= b["h2_kg_per_t"] <= 215             # stoichiometric 188.8 kg H2 per t
    assert 0.5 <= b["efficiency_lhv_over_electricity"] <= 0.62


def test_compression_work_grows_with_pressure_ratio_and_is_zero_without_compression():
    n = np.array([1.0, 0, 0, 0, 0])
    p = process.Plant()
    assert process.compression_work(n, 313.15, 70.0, 70.0, p) == 0.0
    assert process.compression_work(n, 313.15, 1.5, 70.0, p) > process.compression_work(n, 313.15, 30.0, 70.0, p) > 0


def test_pinch_energy_balance_and_isothermal_case():
    # one hot stream 400 -> 300 K with 100 units and one cold stream 290 -> 350 K with 60 units: no hot utility needed
    r = pinch.problem_table([("h", 400.0, 300.0, 100.0)], [("c", 290.0, 350.0, 60.0)], dt_min=10.0)
    assert r["hot_utility"] == pytest.approx(0.0, abs=1e-9)
    assert r["cold_utility"] == pytest.approx(40.0, abs=1e-9)
    # a cold stream hotter than the hot one needs all its heat from outside
    r = pinch.problem_table([("h", 350.0, 300.0, 50.0)], [("c", 400.0, 450.0, 70.0)], dt_min=10.0)
    assert r["hot_utility"] == pytest.approx(70.0) and r["cold_utility"] == pytest.approx(50.0)


def test_plant_pinch_summary_is_consistent():
    s = pinch.summary()
    assert s["cold_demand_kwh_per_t"] - s["min_hot_utility_kwh_per_t"] == pytest.approx(s["heat_recovered_kwh_per_t"])
    assert s["min_cold_utility_kwh_per_t"] - s["min_hot_utility_kwh_per_t"] == pytest.approx(s["hot_available_kwh_per_t"] - s["cold_demand_kwh_per_t"], rel=1e-6)


def test_tea_annuity_and_lcom_add_up():
    c = tea.Costs()
    assert c.crf == pytest.approx(0.08 / (1 - 1.08 ** -20))
    d = tea.Design(100.0, 12.5, 1000.0)
    cap = tea.capex(d, c)
    assert cap["total"] == pytest.approx(1.2 * (100e3 * 1000 + 100e6 + 1000 * 500))
    r = tea.lcom(d, electricity_eur=1e7, production_t=1e5, co2_t=1.5e5, water_t=5e4, c=c)
    parts = r["annualised_capex"] + r["fixed_om"] + r["co2_and_water"] + r["electricity"]
    assert parts == pytest.approx(r["lcom_eur_per_t"])


def test_dispatch_baseload_pays_the_average_price_and_flexibility_pays_less():
    op = dispatch.Operation(kwh_el_per_kg_h2=50.0, h2_kg_per_t=200.0, aux_kwh_per_t=0.0)
    price = np.tile(np.r_[np.full(12, 20.0), np.full(12, 100.0)], 3)             # 72 h, cheap half day, dear half day
    target = 10.0 * 72 * 0.5                                                       # 360 t; reactor 10 t/h
    base = dispatch.solve_block(price, tea.Design(electrolyser_mw=100.0, reactor_t_per_h=10.0, storage_kg=0.0), op, target)
    # 10 t/h x 200 kg/t = 2000 kg/h of hydrogen = 100 MWh/h: running 36 h at full rate; with no storage the cheap 36 h do it all
    assert base["feasible"] and base["cost_eur"] == pytest.approx(36 * 100 * 20.0, rel=1e-6)
    assert base["production_t"] == pytest.approx(360.0, abs=1e-6)
    # a target above what the cheap hours can carry forces dear hours
    tight = dispatch.solve_block(price, tea.Design(100.0, 10.0, 0.0), op, 10.0 * 72 * 0.75)
    assert tight["cost_eur"] == pytest.approx(36 * 100 * 20.0 + 18 * 100 * 100.0, rel=1e-6)


def test_dispatch_storage_lets_a_small_reactor_use_cheap_hours():
    op = dispatch.Operation(kwh_el_per_kg_h2=50.0, h2_kg_per_t=200.0, aux_kwh_per_t=0.0)
    price = np.tile(np.r_[np.full(12, 20.0), np.full(12, 100.0)], 2)             # 48 h
    des_no = tea.Design(electrolyser_mw=200.0, reactor_t_per_h=5.0, storage_kg=0.0)   # reactor must also run in dear hours
    des_st = tea.Design(electrolyser_mw=200.0, reactor_t_per_h=5.0, storage_kg=30000.0)
    target = 5.0 * 48 * 0.5
    a = dispatch.solve_block(price, des_no, op, target)
    b = dispatch.solve_block(price, des_st, op, target)
    assert b["cost_eur"] <= a["cost_eur"] + 1e-6
