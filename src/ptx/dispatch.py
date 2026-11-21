"""Hourly operation of the plant under electricity prices: a mixed-integer program per month (HiGHS).

Variables per hour: electrolyser power e (MW), methanol output m (t/h), hydrogen stock s (kg), on/off of the electrolyser and the
reactor. The plant must make at least its monthly share of the annual production target; it minimizes the electricity bill.
Electrolyser: constant specific consumption (partial-load efficiency is not modelled), minimum load; reactor: minimum load, no ramp
limits, no start-up costs, no heat storage. Electricity use: electrolysis, compression and the heat that the pinch analysis leaves
to be supplied (as electric heat, efficiency 1).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

from .tea import Design


@dataclass(frozen=True)
class Operation:
    kwh_el_per_kg_h2: float = 50.0
    h2_kg_per_t: float = 201.7                 # from process.balances
    aux_kwh_per_t: float = 542.0               # compression plus electric heat; set from process.balances and pinch.summary
    electrolyser_min: float = 0.10             # share of nominal power (assumed)
    reactor_min: float = 0.30                  # share of nominal output (assumed)


def solve_block(price: np.ndarray, d: Design, op: Operation, target_t: float, time_limit: float = 10.0, gap: float = 0.02) -> dict:
    """price: EUR/MWh per hour (including adders). Returns cost, production, electricity, status."""
    T = len(price)
    # variable layout: e, m, s, w (electrolyser on), v (reactor on); s has T+1 values (stock at the start of every hour and the end)
    ne, nm, ns = T, T, T + 1
    o_e, o_m, o_s = 0, ne, ne + nm
    o_w = o_s + ns
    o_v = o_w + T
    n = o_v + T
    c = np.zeros(n)
    c[o_e:o_e + T] = price
    c[o_m:o_m + T] = price * op.aux_kwh_per_t / 1000.0       # MW of auxiliary load per t/h
    rows, cols, vals, lo, hi = [], [], [], [], []
    r = 0

    def add(entries, l, u):
        nonlocal r
        for j, v in entries:
            rows.append(r); cols.append(j); vals.append(v)
        lo.append(l); hi.append(u); r += 1

    kg_per_mwh = 1000.0 / op.kwh_el_per_kg_h2                    # kg of hydrogen per MWh of electrolyser power
    for t in range(T):
        add([(o_s + t + 1, 1.0), (o_s + t, -1.0), (o_e + t, -kg_per_mwh), (o_m + t, op.h2_kg_per_t)], 0.0, 0.0)   # stock balance
        add([(o_e + t, 1.0), (o_w + t, -d.electrolyser_mw)], -np.inf, 0.0)
        add([(o_e + t, 1.0), (o_w + t, -op.electrolyser_min * d.electrolyser_mw)], 0.0, np.inf)
        add([(o_m + t, 1.0), (o_v + t, -d.reactor_t_per_h)], -np.inf, 0.0)
        add([(o_m + t, 1.0), (o_v + t, -op.reactor_min * d.reactor_t_per_h)], 0.0, np.inf)
    add([(o_m + t, 1.0) for t in range(T)], target_t, np.inf)
    add([(o_s + 0, 1.0)], 0.5 * d.storage_kg, 0.5 * d.storage_kg)           # the stock starts and ends the block at half
    add([(o_s + T, 1.0)], 0.5 * d.storage_kg, np.inf)
    A = sparse.csr_matrix((vals, (rows, cols)), shape=(r, n))
    lb = np.zeros(n)
    ub = np.full(n, np.inf)
    ub[o_e:o_e + T] = d.electrolyser_mw
    ub[o_m:o_m + T] = d.reactor_t_per_h
    ub[o_s:o_s + ns] = d.storage_kg
    ub[o_w:o_w + 2 * T] = 1.0
    integrality = np.zeros(n)
    integrality[o_w:o_w + 2 * T] = 1
    res = milp(c, constraints=LinearConstraint(A, lo, hi), bounds=Bounds(lb, ub), integrality=integrality,
               options={"time_limit": time_limit, "mip_rel_gap": gap, "presolve": True})
    if res.x is None:
        return {"status": res.status, "feasible": False}
    x = res.x
    e, m = x[o_e:o_e + T], x[o_m:o_m + T]
    return {"status": int(res.status), "feasible": True, "cost_eur": float(c @ x), "production_t": float(m.sum()),
            "electricity_mwh": float(e.sum() + m.sum() * op.aux_kwh_per_t / 1000.0), "electrolyser_mwh": float(e.sum()),
            "hours_reactor_on": int((x[o_v:o_v + T] > 0.5).sum()), "hours_electrolyser_on": int((x[o_w:o_w + T] > 0.5).sum()),
            "mip_gap": float(res.mip_gap) if res.mip_gap is not None else None}
