"""Techno-economic model: capital and operating cost of a power-to-methanol plant and its levelized cost of methanol (LCOM).

All cost figures are illustrative assumptions of this study (no vendor quotes, no literature calibration).
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Costs:
    electrolyser_eur_per_kw: float = 1000.0          # installed, system boundary at the stack outlet (assumed)
    synthesis_ref_eur: float = 100e6                 # methanol synthesis, distillation, CO2 and recycle compression at 12.5 t/h (assumed)
    synthesis_ref_t_per_h: float = 12.5
    synthesis_exponent: float = 0.65                 # scale law (assumed)
    h2_storage_eur_per_kg: float = 500.0             # compressed hydrogen buffer (assumed)
    indirect: float = 0.20                           # engineering, installation, contingency on equipment (assumed)
    fixed_om: float = 0.03                           # per year, share of the total capital cost (assumed)
    co2_eur_per_t: float = 60.0                      # biogenic CO2 delivered (assumed)
    water_eur_per_t: float = 5.0
    discount_rate: float = 0.08
    life_years: int = 20

    @property
    def crf(self) -> float:
        r, n = self.discount_rate, self.life_years
        return r / (1 - (1 + r) ** -n)


@dataclass(frozen=True)
class Design:
    electrolyser_mw: float
    reactor_t_per_h: float
    storage_kg: float = 0.0


def capex(d: Design, c: Costs = Costs()) -> dict:
    el = d.electrolyser_mw * 1000 * c.electrolyser_eur_per_kw
    syn = c.synthesis_ref_eur * (d.reactor_t_per_h / c.synthesis_ref_t_per_h) ** c.synthesis_exponent
    sto = d.storage_kg * c.h2_storage_eur_per_kg
    eq = el + syn + sto
    return {"electrolyser": el, "synthesis": syn, "storage": sto, "indirect": c.indirect * eq, "total": (1 + c.indirect) * eq}


def lcom(d: Design, electricity_eur: float, production_t: float, co2_t: float, water_t: float, c: Costs = Costs()) -> dict:
    """EUR per tonne of methanol. electricity_eur: the year's electricity bill of the dispatch (energy price plus adders)."""
    cap = capex(d, c)
    annual_capex = c.crf * cap["total"]
    fixed = c.fixed_om * cap["total"]
    var = co2_t * c.co2_eur_per_t + water_t * c.water_eur_per_t
    total = annual_capex + fixed + var + electricity_eur
    return {"capex_eur": cap["total"], "annualised_capex": annual_capex / production_t, "fixed_om": fixed / production_t,
            "co2_and_water": var / production_t, "electricity": electricity_eur / production_t, "lcom_eur_per_t": total / production_t}
