"""Process balances, pinch analysis, dispatch of 18 designs under 2024 prices, LCOM and sensitivities.

    python scripts/run_study.py process | dispatch | other_years | report

dispatch: 18 designs x 12 months of MILPs on 8 processes (about 15 minutes); other_years: the cheapest flexible design and the
baseload design under the 2023 and 2025 prices (about 5 minutes); report: tables, figures and results/summary.json.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ptx import dispatch as dp, pinch, process, tea  # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"
PRICES = ROOT / "data" / "prices_de_2023_2025.csv"      # hourly day-ahead prices DE-LU (SMARD), EUR/MWh, from the power-market repository
TARGET_T = 85_000.0                       # annual production target, t of methanol
R_LIST = [9.7, 12.5, 18.75]               # reactor nameplate, t/h (9.7 is the baseload size for the target)
EL_MULT = [1.0, 1.5, 2.5]                 # electrolyser power as a multiple of what the reactor needs at nameplate
STORAGE_H = [0.0, 12.0]                   # hydrogen storage in hours of reactor consumption at nameplate


def designs(proc: dict) -> list[tea.Design]:
    out = []
    for R in R_LIST:
        mw_per_r = proc["h2_kg_per_t"] * proc["kwh_electrolysis_per_t"] / proc["h2_kg_per_t"] / 1000.0   # MW per t/h
        for m in EL_MULT:
            for h in STORAGE_H:
                out.append(tea.Design(electrolyser_mw=round(m * R * mw_per_r, 2), reactor_t_per_h=R, storage_kg=round(h * R * proc["h2_kg_per_t"], 1)))
    return out


def operation(proc: dict, pin: dict) -> dp.Operation:
    return dp.Operation(h2_kg_per_t=proc["h2_kg_per_t"], aux_kwh_per_t=proc["kwh_compression_per_t"] + pin["min_hot_utility_kwh_per_t"])


def prices(year: int) -> pd.DataFrame:
    d = pd.read_csv(PRICES)
    d["ts"] = pd.to_datetime(d["ts_utc"], utc=True)
    d = d[d.ts.dt.year == year]
    return d.assign(month=d.ts.dt.month)


def _task(args):
    year, di, des, month, op = args
    d = prices(year)
    p = d[d.month == month]["price"].to_numpy(float)
    target = TARGET_T * len(p) / 8784.0        # 85 kt for the 8,784 hours of 2024; non-leap years scale with their hours
    r = dp.solve_block(p, des, op, target, time_limit=10.0, gap=0.02)
    return {"year": year, "design": di, "month": month, **r}


def stage_process():
    RES.mkdir(exist_ok=True)
    proc = process.balances()
    pin = pinch.summary()
    pin20 = pinch.summary(dt_min=20.0)
    (RES / "process.json").write_text(json.dumps({"balances": proc, "pinch_dtmin10": pin, "pinch_dtmin20": pin20,
                                                   "reaction_enthalpy_kj_per_kmol": process.reaction_enthalpy(298.15),
                                                   "reaction_enthalpy_at_reactor_kj_per_kmol": process.reaction_enthalpy(process.Plant().temp_k)},
                                                  indent=1, default=float), encoding="utf-8")
    print(json.dumps(proc, indent=1, default=float)[:1500])


def load_proc():
    j = json.loads((RES / "process.json").read_text())
    return j["balances"], j["pinch_dtmin10"]


def run_dispatch(year: int, which: list[int] | None, name: str):
    proc, pin = load_proc()
    des, op = designs(proc), operation(proc, pin)
    idx = range(len(des)) if which is None else which
    tasks = [(year, i, des[i], m, op) for i in idx for m in range(1, 13)]
    with ProcessPoolExecutor(8) as ex:
        rows = list(ex.map(_task, tasks, chunksize=1))
    df = pd.DataFrame(rows)
    df.to_csv(RES / name, index=False, float_format="%.3f")
    print(df.groupby("design")["feasible"].mean().round(2).to_dict())


def lcom_table(df: pd.DataFrame, proc: dict, des: list, costs: tea.Costs = tea.Costs(), adder: float = 0.0) -> pd.DataFrame:
    rows = []
    for di, g in df.groupby("design"):
        if not g["feasible"].all() or len(g) < 12:
            rows.append({"design": di, "feasible": False})
            continue
        prod = g["production_t"].sum()
        el_bill = g["cost_eur"].sum() + adder * g["electricity_mwh"].sum()
        d = des[di]
        r = tea.lcom(d, el_bill, prod, prod * proc["co2_t_per_t"], prod * proc["water_t_per_t"], costs)
        rows.append({"design": di, "feasible": True, "electrolyser_mw": d.electrolyser_mw, "reactor_t_per_h": d.reactor_t_per_h,
                     "storage_kg": d.storage_kg, "production_t": prod, "electricity_mwh": g["electricity_mwh"].sum(),
                     "avg_price_paid": g["cost_eur"].sum() / g["electricity_mwh"].sum(), **r})
    return pd.DataFrame(rows)


def stage_dispatch():
    run_dispatch(2024, None, "dispatch_2024.csv")


def stage_other_years():
    proc, pin = load_proc()
    des = designs(proc)
    t = lcom_table(pd.read_csv(RES / "dispatch_2024.csv"), proc, des)
    best = int(t.loc[t["lcom_eur_per_t"].idxmin(), "design"])
    base = [i for i, d in enumerate(des) if d.reactor_t_per_h == R_LIST[0] and abs(d.electrolyser_mw / (d.reactor_t_per_h * 10.0838) - 1.0) < 0.02 and d.storage_kg == 0][0]
    for y in (2023, 2025):
        run_dispatch(y, sorted({best, base}), f"dispatch_{y}.csv")


def stage_report():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    proc, pin = load_proc()
    des = designs(proc)
    df = pd.read_csv(RES / "dispatch_2024.csv")
    t = lcom_table(df, proc, des)
    t.to_csv(RES / "lcom_designs_2024.csv", index=False, float_format="%.3f")
    ok = t[t["feasible"]]
    best = ok.loc[ok["lcom_eur_per_t"].idxmin()]
    base = ok[(ok.reactor_t_per_h == R_LIST[0]) & (ok.storage_kg == 0) & (ok.electrolyser_mw / (ok.reactor_t_per_h * 10.0838) < 1.02)].iloc[0]
    out = {"best_design": best.to_dict(), "baseload_design": base.to_dict(), "designs": int(len(ok)), "infeasible": int((~t["feasible"]).sum())}
    gaps = df["mip_gap"].dropna()
    out["mip_gap_max"] = float(gaps.max()) if len(gaps) else None
    out["non_optimal_blocks"] = int((df["status"] != 0).sum())
    out["blocks"] = int(len(df))
    # cost sensitivities that do not change the dispatch
    sens = {}
    di_b, di_f = int(base["design"]), int(best["design"])
    g = {k: df[df.design == k] for k in (di_b, di_f)}
    def lc(k, costs=tea.Costs(), adder=0.0, dff=None):
        return float(lcom_table((dff if dff is not None else df)[(dff if dff is not None else df).design == k], proc, des, costs, adder).iloc[0]["lcom_eur_per_t"])
    from dataclasses import replace
    for label, kw in (("electrolyser capex 600", dict(costs=replace(tea.Costs(), electrolyser_eur_per_kw=600.0))),
                      ("electrolyser capex 1500", dict(costs=replace(tea.Costs(), electrolyser_eur_per_kw=1500.0))),
                      ("discount rate 5%", dict(costs=replace(tea.Costs(), discount_rate=0.05))),
                      ("discount rate 10%", dict(costs=replace(tea.Costs(), discount_rate=0.10))),
                      ("CO2 0 EUR/t", dict(costs=replace(tea.Costs(), co2_eur_per_t=0.0))),
                      ("CO2 150 EUR/t", dict(costs=replace(tea.Costs(), co2_eur_per_t=150.0))),
                      ("electricity +50 EUR/MWh (grid charges)", dict(adder=50.0)),
                      ("electricity +100 EUR/MWh", dict(adder=100.0))):
        sens[label] = {"baseload": lc(di_b, **kw), "best_flexible": lc(di_f, **kw)}
    for y in (2023, 2025):
        f = RES / f"dispatch_{y}.csv"
        if f.exists():
            dy = pd.read_csv(f)
            sens[f"prices {y}"] = {"baseload": lc(di_b, dff=dy), "best_flexible": lc(di_f, dff=dy)}
    sens["prices 2024 (base)"] = {"baseload": lc(di_b), "best_flexible": lc(di_f)}
    out["sensitivity_lcom_eur_per_t"] = sens
    (RES / "summary.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    print(json.dumps({k: v for k, v in out.items() if k != "sensitivity_lcom_eur_per_t"}, indent=1, default=float)[:3000])
    print(json.dumps(sens, indent=1))
    # figures
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for h, mk in ((0.0, "o"), (STORAGE_H[1] * 1.0, "s")):
        pass
    labels = [f"R{r:g}/E{e:.0f}MW/S{s/1000:.0f}t" for r, e, s in zip(ok.reactor_t_per_h, ok.electrolyser_mw, ok.storage_kg)]
    order = ok.sort_values("lcom_eur_per_t")
    parts = ["annualised_capex", "fixed_om", "co2_and_water", "electricity"]
    bottom = np.zeros(len(order))
    for p_, col in zip(parts, ["#1f77b4", "#aec7e8", "#2ca02c", "#d62728"]):
        ax[0].barh(range(len(order)), order[p_], left=bottom, color=col, label=p_.replace("_", " "))
        bottom += order[p_].to_numpy()
    ax[0].set_yticks(range(len(order)), [f"R{r:g} E{e:.0f} S{s/1000:.1f}t" for r, e, s in zip(order.reactor_t_per_h, order.electrolyser_mw, order.storage_kg)], fontsize=6)
    ax[0].invert_yaxis()
    ax[0].set_xlabel("EUR per tonne of methanol")
    ax[0].legend(fontsize=7)
    ax[0].set_title("LCOM of the 18 designs, 2024 prices")
    ax[1].scatter(ok.avg_price_paid, ok.lcom_eur_per_t, c=ok.electrolyser_mw / (ok.reactor_t_per_h * 10.0838), cmap="viridis")
    ax[1].set_xlabel("average electricity price paid (EUR/MWh)")
    ax[1].set_ylabel("LCOM (EUR/t)")
    ax[1].set_title("Colour: electrolyser size / reactor need")
    fig.tight_layout()
    fig.savefig(FIG / "lcom_designs.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    RES.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    for st in sys.argv[1:]:
        {"process": stage_process, "dispatch": stage_dispatch, "other_years": stage_other_years, "report": stage_report}[st]()
