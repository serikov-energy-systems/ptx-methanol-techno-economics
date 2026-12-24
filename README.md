# ptx-methanol-techno-economics

What does it cost to make methanol from electricity, water and CO2, and does flexible operation under hourly electricity prices
lower the cost? A study of a power-to-methanol plant: mass and energy balances of the synthesis loop with Cantera and CoolProp,
heat integration by pinch analysis, a techno-economic model with a levelized cost of methanol (LCOM), and a mixed-integer dispatch
model on the hourly German day-ahead prices of 2023 to 2025, with a comparison of 18 designs (reactor size, electrolyser size, hydrogen
storage).

Research and portfolio project. **Every technical and cost parameter is an illustrative assumption of this study, not taken from a
publication, a vendor or a plant**; the results show mechanisms and orders of magnitude and are not a design or a cost estimate for any
project. No process simulator (Aspen Plus, HYSYS, DWSIM) was used.

## Process model (`src/ptx/process.py`)

Per tonne of methanol the plant takes CO2 and hydrogen from an electrolyser (50 kWh per kg H2 at nominal load, 30 bar), compresses both to
70 bar, converts them in a catalytic reactor at 250 degrees C, condenses methanol and water at 40 degrees C, recycles the gas with a 2%
purge and distils the liquid (reflux ratio 1.2).

- **Chemistry:** CO2 + 3 H2 -> CH3OH + H2O and the reverse water-gas shift CO2 + H2 -> CO + H2O. Cantera (ideal gas, five species)
  solves the chemical equilibrium on the inlet composition of every pass, recycle included; the reactor reaches 90% of the way to equilibrium
  (assumed). Real-gas effects at 70 bar are not modelled, so equilibrium conversions are approximate.
- **Loop:** fixed-point iteration on the recycle and purge flows; carbon, hydrogen and oxygen balances close to 1e-10 kmol per kmol of CO2.
- **Energy:** compression work (ideal gas, 75% isentropic efficiency, stages of ratio at most 3.5 with intercooling), reaction heat from the
  reaction enthalpies at reactor temperature (Cantera), condensation and reboiler duties from CoolProp heats of vaporization.

| Per tonne of methanol | Value |
|---|---|
| CO2 fed (stoichiometric minimum 1.374 t) | 1.467 t |
| Hydrogen fed (stoichiometric minimum 188.8 kg) | 201.7 kg |
| Water produced | 0.565 t |
| Electricity: electrolysis, compression | 10,084 kWh, 260 kWh |
| Carbon fed that ends up as methanol | 93.6% (the rest leaves with the purge) |
| CO2 conversion per pass, recycle ratio | 24.3%, 3.07 |
| Efficiency: heating value of the methanol over the electricity of electrolysis and compression | 53.5% |

Checks (`tests/test_ptx.py`): the reaction enthalpy of the synthesis at 298 K is -49.3 kJ/mol and that of the shift +41.2 kJ/mol, as
the standard enthalpies of formation give; the heating value of liquid methanol comes out at 19.9 MJ/kg; carbon, hydrogen and oxygen balances
close; the CO2 and hydrogen use lies between the stoichiometric minimum and 15% above it; less purge gives more methanol. **A comparison with
a process simulator was not done.**

## Heat integration (`src/ptx/pinch.py`)

Pinch analysis (problem table, minimum temperature difference 10 K) of four hot streams (reaction heat at 250 degrees C, effluent cooling,
condensation, cooling below condensation) and two cold streams (feed heating to the reactor, reboiler at 100 degrees C).

| kWh of heat per tonne of methanol | |
|---|---|
| Heat released by the reaction | 508 |
| Hot streams in total, cold demand (feed heating 1,023 + reboiler 672) | 2,076; 1,695 |
| Minimum external heat (10 K; 20 K) | 282; 330 |
| Share of the cold demand covered by the plant's own heat (10 K; 20 K) | 83%; 81% |

The pinch lies at about 345 K (shifted). The remaining heat is supplied as electric heat in the dispatch model (282 kWh per tonne).

## Techno-economic model (`src/ptx/tea.py`) and dispatch (`src/ptx/dispatch.py`)

- **Capital cost (assumed):** electrolyser 1,000 EUR/kW; synthesis, distillation and compression 100 MEUR at 12.5 t/h of methanol with a scale
  exponent of 0.65; hydrogen storage 500 EUR/kg; 20% indirect cost; fixed operation and maintenance 3% of the capital cost a year; annuity at
  8% over 20 years. **Operating cost (assumed):** biogenic CO2 60 EUR/t, water 5 EUR/t.
- **Electricity:** hourly day-ahead price DE-LU (SMARD, copy in `data/prices_de_2023_2025.csv`) with no grid charges or levies unless stated.
- **Dispatch:** a mixed-integer program per month (HiGHS): electrolyser power, methanol output and hydrogen stock every hour, on and off
  of electrolyser (minimum load 10%) and reactor (minimum load 30%), a monthly share of an annual production target of 85,000 t, and a hydrogen
  stock that starts and ends the month at half. The plant minimizes its electricity bill. No start-up costs, ramp limits or heat storage;
  constant electrolyser efficiency (the partial-load efficiency is not modelled).
- **Designs:** reactor nameplate 9.7 t/h (the size that makes 85,000 t running all the year: the baseload plant), 12.5 and 18.75 t/h;
  electrolyser 1, 1.5 and 2.5 times the power that the reactor needs at nameplate; hydrogen storage of 0 or 12 hours of reactor
  consumption: 18 designs, 12 monthly programs each (all solved to a gap of at most 0.2%).

## Results

![LCOM of the 18 designs](figures/lcom_designs.png)

| Design (2024 prices, 85,000 t a year) | Capital cost | Average price paid | LCOM |
|---|---|---|---|
| Baseload: reactor 9.7 t/h, electrolyser 98 MW, no storage | 219 MEUR | 77.9 EUR/MWh | 1,258 EUR/t |
| **Cheapest: reactor 12.5 t/h, electrolyser 126 MW, no storage** | 271 MEUR | 62.7 EUR/MWh | **1,178 EUR/t** |
| Reactor 9.7 t/h, electrolyser 147 MW, 23.5 t of hydrogen storage | 292 MEUR | 60.8 EUR/MWh | 1,189 EUR/t |
| Reactor 12.5 t/h, electrolyser 189 MW, 30 t of storage | 365 MEUR | 50.3 EUR/MWh | 1,192 EUR/t |
| Reactor 18.75 t/h, electrolyser 473 MW, 45 t of storage (largest) | 751 MEUR | 25.0 EUR/MWh | 1,521 EUR/t |

- **Electricity is the largest cost: 57% of the LCOM in the cheapest design (666 of 1,178 EUR/t) and 66% in the baseload design (827 of 1,258)**; the
  plant uses 903 GWh a year. At the assumed costs the LCOM is about 1,200 EUR/t; I have not compared it here with market prices of methanol.
- **Flexibility pays a little.** The cheapest design is 6.4% below the baseload plant: a reactor 29% larger than needed runs 6,803 hours instead
  of 8,772 and buys at 62.7 EUR/MWh instead of the 2024 average of 78.5. Oversizing the electrolyser and adding storage lowers the average
  price paid down to 25 EUR/MWh but the extra capital cost is larger than the saving: the designs with the cheapest electricity are not the
  cheapest overall. The five best designs lie within 2.4% of each other (1,178 to 1,206 EUR/t), so the ranking among them is not robust.
- **Storage is needed to use an oversized electrolyser** (reactor 9.7 t/h, electrolyser 147 MW: 1,349 EUR/t without storage, 1,189 with), but
  adds nothing when the electrolyser just matches the reactor (1,178 against 1,206).
- **Sensitivities** (LCOM in EUR/t, baseload and the cheapest design, both kept as they are, not re-optimized):

| Change | Baseload | Cheapest design |
|---|---|---|
| Base case (2024 prices) | 1,258 | 1,178 |
| Prices of 2023 (mean 95.2 EUR/MWh) | 1,439 | 1,363 |
| Prices of 2025 (mean 89.3 EUR/MWh) | 1,375 | 1,287 |
| Electrolyser 600 / 1,500 EUR/kW | 1,185 / 1,349 | 1,084 / 1,295 |
| Discount rate 5% / 10% | 1,202 / 1,298 | 1,109 / 1,227 |
| CO2 0 / 150 EUR/t | 1,170 / 1,390 | 1,090 / 1,310 |
| Grid charges and levies +50 / +100 EUR/MWh | 1,789 / 2,321 | 1,709 / 2,240 |

The gap between the two designs stays between 54 and 102 EUR/t (4 to 9%) in every row of the table. For the price years 2023 and 2025 the two
designs were run again on the prices of that year (the annual target scales with the hours of the year: 85,000 t for 2024 with 8,784 hours); the
best design for each year was not searched again.

## What this is not

- Not a process simulation in Aspen Plus or HYSYS, and not checked against one; an ideal-gas equilibrium model with fixed approach, no kinetics,
  no real-gas corrections, a single reactor, a shortcut column.
- Not a design or cost estimate: all costs, efficiencies and temperatures are assumptions; no vendor or literature values.
- No flexibility limits of the real plant (ramping, start-up, catalyst ageing), no heat storage, no direct supply from a wind or solar farm,
  no CO2 source model (CO2 is bought at a fixed price), no biogas.
- One year of operation per price year; the design grid has 18 points; differences of a few percent between designs are within what the
  assumptions can change.

## Run

```
pip install -e ".[test]"          # CoolProp and Cantera are installed with the project
python scripts/run_study.py process dispatch other_years report     # under an hour on 8 cores, mostly the dispatch
pytest
```

Code: MIT licence. Data keep the licences of their sources.
