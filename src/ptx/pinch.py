"""Pinch analysis (problem table algorithm) of the methanol plant: minimum hot and cold utility and the share of the reboiler and
feed heating that the plant's own heat can cover. Streams are given as (supply K, target K, duty); isothermal duties (reaction,
boiling, condensation) are spread over 1 K."""
from __future__ import annotations

import numpy as np

from .process import Plant, balances


def streams(p: Plant = Plant()) -> dict:
    b = balances(p)
    h = b["heat_kwh_per_t"]
    t = p.temp_k
    hot = [("reaction heat", t, t - 1.0, h["reaction_released"]),
           ("effluent cooling", t - 1.0, 350.0, h["effluent_cooling"] * (t - 1 - 350.0) / (t - p.condenser_k)),
           ("condensation", 350.0, 340.0, h["condensation"]),
           ("effluent below condensation", 340.0, p.condenser_k,
            h["effluent_cooling"] * (340.0 - p.condenser_k) / (t - p.condenser_k))]
    cold = [("feed preheat", p.t_feed_k, t, h["feed_preheat"]),
            ("reboiler", 373.15, 374.15, h["reboiler"])]
    return {"hot": hot, "cold": cold}


def problem_table(hot, cold, dt_min: float = 10.0) -> dict:
    """hot, cold: lists of (name, T_supply, T_target, duty). Returns minimum utilities, pinch temperature (shifted, K) and the cascade."""
    H = [(s - dt_min / 2, t - dt_min / 2, q) for _, s, t, q in hot]
    C = [(s + dt_min / 2, t + dt_min / 2, q) for _, s, t, q in cold]
    temps = sorted({x for s in H + C for x in s[:2]}, reverse=True)
    net = []
    for hi, lo in zip(temps[:-1], temps[1:]):
        dh = 0.0
        for s, t, q in H:                                    # hot streams give heat
            top, bot = max(s, t), min(s, t)
            ov = max(0.0, min(hi, top) - max(lo, bot))
            dh += q * ov / (top - bot)
        for s, t, q in C:
            top, bot = max(s, t), min(s, t)
            ov = max(0.0, min(hi, top) - max(lo, bot))
            dh -= q * ov / (top - bot)
        net.append(dh)
    cascade = np.concatenate([[0.0], np.cumsum(net)])
    hot_utility = float(-cascade.min())
    cold_utility = float(cascade[-1] + hot_utility)
    pinch = float(temps[int(np.argmin(cascade))])
    return {"hot_utility": hot_utility, "cold_utility": cold_utility, "pinch_shifted_k": pinch, "cascade": cascade.tolist(), "temps": temps}


def summary(p: Plant = Plant(), dt_min: float = 10.0) -> dict:
    s = streams(p)
    pt = problem_table(s["hot"], s["cold"], dt_min)
    q_hot = sum(x[3] for x in s["hot"])
    q_cold = sum(x[3] for x in s["cold"])
    return {"hot_available_kwh_per_t": q_hot, "cold_demand_kwh_per_t": q_cold, "min_hot_utility_kwh_per_t": pt["hot_utility"],
            "min_cold_utility_kwh_per_t": pt["cold_utility"], "heat_recovered_kwh_per_t": q_cold - pt["hot_utility"],
            "share_of_cold_demand_recovered": 1 - pt["hot_utility"] / q_cold, "pinch_shifted_k": pt["pinch_shifted_k"], "dt_min": dt_min}
