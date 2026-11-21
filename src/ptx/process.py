"""Mass and energy balances of a CO2-to-methanol plant: electrolysis, compression, synthesis loop with recycle and purge,
condensation and distillation (steady state, per kmol of CO2 fed).

Chemistry (Cantera, ideal gas, species CO2, H2, CH3OH, H2O, CO): CO2 + 3 H2 -> CH3OH + H2O and the reverse water-gas shift
CO2 + H2 -> CO + H2O. The reactor leaves a fixed fraction (`approach`) of the way from its inlet composition to chemical
equilibrium at its temperature and pressure; equilibrium is solved by Cantera on the inlet composition of every pass, including the
recycle. Real-gas effects (fugacity coefficients) at 70 bar are not modelled, so equilibrium conversions are approximate.
Properties of the liquids (heats of vaporization) come from CoolProp. Everything marked "assumed" in `Plant` is an illustrative value.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

SPECIES = ["CO2", "H2", "CH3OH", "H2O", "CO"]
_GAS = None


def gas():
    global _GAS
    if _GAS is None:
        import cantera as ct
        sp = [s for s in ct.Species.list_from_file("gri30.yaml") if s.name in SPECIES]
        sp.sort(key=lambda s: SPECIES.index(s.name))
        _GAS = ct.Solution(thermo="ideal-gas", species=sp)
    return _GAS


@dataclass(frozen=True)
class Plant:
    temp_k: float = 523.15                 # reactor temperature (assumed typical for Cu/ZnO catalysts)
    pressure_bar: float = 70.0             # reactor pressure (assumed)
    approach: float = 0.9                  # fraction of the distance to equilibrium reached per pass (assumed)
    condenser_k: float = 313.15            # separation temperature (assumed)
    recovery: float = 0.99                 # share of CH3OH and H2O in the reactor outlet that is condensed (assumed)
    purge: float = 0.02                    # share of the recycle gas that is purged (assumed)
    reflux: float = 1.2                    # reflux ratio of the methanol column (assumed)
    electrolyser_kwh_per_kg: float = 50.0  # system, nominal load (assumed; LHV efficiency 66.7%)
    h2_supply_bar: float = 30.0            # electrolyser outlet (assumed)
    co2_supply_bar: float = 1.5            # captured CO2 (assumed)
    compressor_eff: float = 0.75           # isentropic (assumed)
    pressure_ratio_stage: float = 3.5
    loop_dp_bar: float = 5.0               # pressure drop of the loop, recovered by the recycle compressor (assumed)
    t_feed_k: float = 313.15               # feed temperature after the last intercooler


MW = {"CO2": 44.009, "H2": 2.016, "CH3OH": 32.042, "H2O": 18.015, "CO": 28.010}   # kg/kmol
ATOMS = {"CO2": (1, 0, 2), "H2": (0, 2, 0), "CH3OH": (1, 4, 1), "H2O": (0, 2, 1), "CO": (1, 0, 1)}   # C, H, O


def equilibrium(n_in: np.ndarray, T: float, P_bar: float) -> np.ndarray:
    """Equilibrium moles (same total of each element) for inlet moles in the order of SPECIES."""
    g = gas()
    x = n_in / n_in.sum()
    g.TPX = T, P_bar * 1e5, {s: max(v, 0.0) for s, v in zip(SPECIES, x)}
    g.equilibrate("TP")
    xe = g.X[[g.species_index(s) for s in SPECIES]]
    c_in = sum(n * ATOMS[s][0] for s, n in zip(SPECIES, n_in))
    c_per = sum(xi * ATOMS[s][0] for s, xi in zip(SPECIES, xe))
    return xe * (c_in / c_per)


def reactor(n_in: np.ndarray, p: Plant) -> np.ndarray:
    return n_in + p.approach * (equilibrium(n_in, p.temp_k, p.pressure_bar) - n_in)


def loop(p: Plant, co2_fresh: float = 1.0, tol: float = 1e-10, max_iter: int = 2000) -> dict:
    """Steady state of the synthesis loop. Fresh feed: co2_fresh kmol CO2 and 3 co2_fresh kmol H2. Returns streams in kmol."""
    fresh = np.array([co2_fresh, 3 * co2_fresh, 0.0, 0.0, 0.0])
    rec = np.zeros(5)
    for it in range(max_iter):
        n_in = fresh + rec
        n_out = reactor(n_in, p)
        liquid = np.zeros(5)
        for s in ("CH3OH", "H2O"):
            liquid[SPECIES.index(s)] = p.recovery * n_out[SPECIES.index(s)]
        gas_out = n_out - liquid
        new_rec = (1 - p.purge) * gas_out
        if np.abs(new_rec - rec).max() < tol * max(1.0, co2_fresh):
            rec = new_rec
            break
        rec = 0.5 * rec + 0.5 * new_rec
    n_in = fresh + rec
    n_out = reactor(n_in, p)
    liquid = np.zeros(5)
    for s in ("CH3OH", "H2O"):
        liquid[SPECIES.index(s)] = p.recovery * n_out[SPECIES.index(s)]
    purge = p.purge * (n_out - liquid)
    rec = (1 - p.purge) * (n_out - liquid)
    return {"fresh": fresh, "reactor_in": n_in, "reactor_out": n_out, "liquid": liquid, "recycle": rec, "purge": purge, "iterations": it + 1}


def element_balance(res: dict) -> dict:
    """Atoms in with the fresh feed minus atoms out with the liquid and the purge (kmol of C, H, O); zero at steady state."""
    out = {}
    for k, name in enumerate("CHO"):
        a_in = sum(n * ATOMS[s][k] for s, n in zip(SPECIES, res["fresh"]))
        a_out = sum((l + q) * ATOMS[s][k] for s, l, q in zip(SPECIES, res["liquid"], res["purge"]))
        out[name] = float(a_in - a_out)
    return out


def _cp_gamma(n: np.ndarray, T: float):
    g = gas()
    g.TPX = T, 1e5, {s: float(v) for s, v in zip(SPECIES, n / n.sum())}
    return g.cp_mole / 1000.0, g.cp_mole / g.cv_mole       # kJ/(kmol K), -


def compression_work(n: np.ndarray, T1: float, P1: float, P2: float, p: Plant) -> float:
    """Work in kJ for the stream n (kmol): stages of equal pressure ratio (at most pressure_ratio_stage), isentropic ideal gas,
    cooled back to T1 between the stages."""
    if P2 <= P1:
        return 0.0
    stages = int(np.ceil(np.log(P2 / P1) / np.log(p.pressure_ratio_stage)))
    r = (P2 / P1) ** (1 / stages)
    cp, gam = _cp_gamma(n, T1)
    w_stage = cp * T1 * (r ** ((gam - 1) / gam) - 1) / p.compressor_eff
    return float(n.sum() * stages * w_stage)


def latent(fluid: str, T: float) -> float:
    """Heat of vaporization in kJ/kmol at temperature T (K) from CoolProp."""
    import CoolProp.CoolProp as CP
    h_v = CP.PropsSI("H", "T", T, "Q", 1, fluid)
    h_l = CP.PropsSI("H", "T", T, "Q", 0, fluid)
    return (h_v - h_l) * MW[{"Methanol": "CH3OH", "Water": "H2O"}[fluid]] / 1000.0


def reaction_enthalpy(T: float) -> dict:
    """kJ/kmol of CO2 + 3 H2 -> CH3OH + H2O(g) and of the water-gas shift CO2 + H2 -> CO + H2O(g) at temperature T."""
    g = gas()
    g.TPX = T, 1e5, {"H2": 1.0}
    h = dict(zip(g.species_names, g.partial_molar_enthalpies / 1000.0))
    return {"methanol": h["CH3OH"] + h["H2O"] - h["CO2"] - 3 * h["H2"], "rwgs": h["CO"] + h["H2O"] - h["CO2"] - h["H2"]}


def lhv_methanol_liquid_kj_per_kmol() -> float:
    """Lower heating value of liquid methanol: gas-phase combustion enthalpy (Cantera) minus the heat of vaporization (CoolProp, 298 K)."""
    g = gas()
    g.TPX = 298.15, 1e5, {"H2": 1.0}
    h = dict(zip(g.species_names, g.partial_molar_enthalpies / 1000.0))
    comb = -(h["CO2"] + 2 * h["H2O"] - h["CH3OH"])            # O2 has zero enthalpy of formation
    return comb - latent("Methanol", 298.15)


def balances(p: Plant = Plant()) -> dict:
    """Per tonne of methanol: feeds, products, electricity, heat duties and efficiency."""
    res = loop(p)
    i = SPECIES.index
    ch3oh = res["liquid"][i("CH3OH")]                           # kmol per kmol CO2
    t_meoh = ch3oh * MW["CH3OH"] / 1000.0                       # tonnes per kmol CO2
    per_t = 1.0 / t_meoh
    h2_kg = res["fresh"][i("H2")] * MW["H2"] * per_t
    co2_t = res["fresh"][i("CO2")] * MW["CO2"] / 1000.0 * per_t
    # electricity
    e_electrolysis = h2_kg * p.electrolyser_kwh_per_kg
    w_h2 = compression_work(np.array([0, res["fresh"][i("H2")], 0, 0, 0]) + 1e-12, p.t_feed_k, p.h2_supply_bar, p.pressure_bar, p)
    w_co2 = compression_work(np.array([res["fresh"][i("CO2")], 0, 0, 0, 0]) + 1e-12, p.t_feed_k, p.co2_supply_bar, p.pressure_bar, p)
    w_rec = compression_work(res["recycle"] + 1e-12, p.t_feed_k, p.pressure_bar - p.loop_dp_bar, p.pressure_bar, p)
    to_kwh = per_t / 3600.0
    # heat duties in kJ per kmol CO2, then per tonne
    dh = reaction_enthalpy(p.temp_k)
    ext_meoh = res["reactor_out"][i("CH3OH")] - res["reactor_in"][i("CH3OH")]
    ext_rwgs = res["reactor_out"][i("CO")] - res["reactor_in"][i("CO")]
    q_react = -(dh["methanol"] * ext_meoh + dh["rwgs"] * ext_rwgs)           # released, kJ
    g = gas()
    n_in = res["reactor_in"]
    cp, _ = _cp_gamma(n_in, 0.5 * (p.t_feed_k + p.temp_k))
    q_preheat = n_in.sum() * cp * (p.temp_k - p.t_feed_k)                   # feed from the cooler to reactor temperature
    n_out = res["reactor_out"]
    cp_o, _ = _cp_gamma(n_out, 0.5 * (p.condenser_k + p.temp_k))
    q_cool = n_out.sum() * cp_o * (p.temp_k - p.condenser_k)                # sensible heat of the effluent
    q_cond = res["liquid"][i("CH3OH")] * latent("Methanol", 340.0) + res["liquid"][i("H2O")] * latent("Water", 340.0)
    q_reb = (p.reflux + 1.0) * ch3oh * latent("Methanol", 338.15)           # column reboiler, product withdrawn as distillate
    lhv = lhv_methanol_liquid_kj_per_kmol()
    heat_kwh_ext = max(q_preheat + q_reb - q_react, 0.0) * to_kwh           # shortfall if the reaction heat were fully reused
    total_el = e_electrolysis + (w_h2 + w_co2 + w_rec) * to_kwh
    return {"methanol_per_kmol_co2": float(ch3oh), "carbon_to_methanol": float(ch3oh), "co2_t_per_t": float(co2_t), "h2_kg_per_t": float(h2_kg),
            "water_t_per_t": float(res["liquid"][i("H2O")] * MW["H2O"] / 1000.0 * per_t),
            "purge_kmol_per_kmol_co2": float(res["purge"].sum()), "iterations": res["iterations"],
            "element_balance": element_balance(res),
            "kwh_electrolysis_per_t": float(e_electrolysis), "kwh_compression_per_t": float((w_h2 + w_co2 + w_rec) * to_kwh),
            "kwh_compression_parts_per_t": {"h2": float(w_h2 * to_kwh), "co2": float(w_co2 * to_kwh), "recycle": float(w_rec * to_kwh)},
            "kwh_el_total_per_t": float(total_el),
            "heat_kwh_per_t": {"reaction_released": float(q_react * to_kwh), "feed_preheat": float(q_preheat * to_kwh),
                               "effluent_cooling": float(q_cool * to_kwh), "condensation": float(q_cond * to_kwh), "reboiler": float(q_reb * to_kwh)},
            "external_heat_kwh_per_t_if_reaction_heat_reused": float(heat_kwh_ext),
            "lhv_kwh_per_t": float(lhv / MW["CH3OH"] * 1000.0 / 3600.0),
            "efficiency_lhv_over_electricity": float(lhv / MW["CH3OH"] * 1000.0 / 3600.0 / total_el),
            "reactor_co2_conversion_per_pass": float(1 - res["reactor_out"][i("CO2")] / res["reactor_in"][i("CO2")]),
            "recycle_ratio": float(res["recycle"].sum() / res["fresh"].sum())}
