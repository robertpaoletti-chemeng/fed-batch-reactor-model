# Fed-batch reactor model for a pharmaceutical reaction

Python model of a fed-batch reactor making 56 kg of a drug intermediate. It chooses the operating recipe, tests it with 1,000 Monte Carlo batches and checks what happens if the cooling fails.

![Cooling failure](results/cooling_failure.png)

**Team:** Robert Paoletti, Edurne Gurrutxaga Izquierdo, Paolo Ozella and Thomas Phelan. Third-year Reaction Engineering project, University College Dublin, autumn 2026.

**Use of AI:** the code was written with help from Claude and ChatGPT, using the team's inputs, equations and assumptions. The report lists how each tool was used and how the output was checked.

---


## How to run (one command)

Install Python 3.10 or newer, then `pip install -r requirements.txt` (NumPy, SciPy, Matplotlib). From this folder, run **`python run_all.py`**. This single command:
- checks the numerics against an independent solver and against exact solutions
- screens candidate recipes and selects one
- runs every study for brief items 4–8, plus the equipment, quench and campaign calculations for items 2–3
- writes all tables, figures, `RESULTS_SUMMARY.md` and `OPERATOR_INSTRUCTIONS.md` to `results/`.

**`python run_all.py --main`** produces the main results for the selected recipe without repeating the recipe screen. On a two-core computer:
- the main results take about 27 s of computation, which meets the Tutorial 3 aim of about 30 s
- the full run takes about 45 s.

Run times exclude writing tables and figures, as Tutorial 3 specifies, and are shorter on computers with more cores. `python run_all.py --quick` uses fewer Monte Carlo draws and is for testing only.

### Running from VS Code on Windows

Open this folder in VS Code (File > Open Folder), open a terminal (Terminal > New Terminal) and type:

```
py -m pip install -r requirements.txt
py run_all.py --main
py run_all.py
```

If `py` is not recognised, use `python` instead. The first command is needed only once. Results appear in the `results` folder; open `results/RESULTS_SUMMARY.md` first.

## Files

| File | What it does |
|---|---|
| `run_all.py` | The single entry point: runs everything in order and writes `results/` |
| `model.py` | Chemistry, material and energy balances, Dynochem heat transfer, a fast batch solver and an independent reference solver |
| `studies.py` | Brief items 4–8: condition scan, uncertainty screen, recipe selection, confirmation, parameter sensitivity, tolerance sweep, QC delay, post-sample action, water tolerance, property and utility sensitivity, cooling failure and detection delay |
| `equipment_campaign.py` | Vessel selection, Dynochem minimum feed time, mixing check, pre-feed cooling, isolation spreadsheet reader, campaign plan and GMP calendar |
| `verification.py` | Numerical checks; the run stops if any check fails |
| `plots.py` | All figures for the report |
| `report.py` | Writes `RESULTS_SUMMARY.md` and `OPERATOR_INSTRUCTIONS.md` from the run's numbers |
| `INPUTS_AND_SOURCES.md` | Every input value, its source and the reason for the choice |
| `REFERENCES.md` | Reference list [R1]–[R38] used in the code and the results |
| `METHOD_AND_DECISIONS.md` | Plain-language explanation of how the recipe and sample time were chosen, what "best" means, how the solver works, and why the campaign numbers are what they are |
| `data/` | `Isolation spreadsheet.xlsx` (read by the code). The native Dynochem files are not included |
| `report/` | Team report |

## Method in brief

- **Chemistry.** Three reactions are modelled:
  - R1: A + NaOEt ⇌ A-salt + EtOH (reversible; the reverse reaction includes ethanol)
  - R2: A-salt → B + NaCl
  - R3: B + NaOEt → C-salt

  Rate constants follow Arrhenius from 25 °C. Keq changes with temperature by van't Hoff, using ΔH1 = −51 kJ/mol. The alternative, a constant Keq = 22, is reported as a sensitivity. All eight species are tracked, including NMP and ethanol. Volume is calculated as total mass divided by solution density.
- **Normal operation.** The reactor temperature is controlled (prescribed), as in Tutorial 3. At every instant the code checks that a jacket at 15 °C could remove the heat. UA is interpolated between the Dynochem 2.1.1 values at the initial and final fills, and warming of the coolant along the jacket is included.
- **Cooling failure (item 8).** Following the brief, the jacket runs at 15 °C from the start. Cooling is lost when half the NaOEt has been fed, then the full energy balance applies with the feed and agitator still running. The code reports three things:
  - the maximum temperature caused by the reaction
  - the maximum temperature by the planned quench time
  - how long it takes the agitator heat to reach 35 °C (there is no heat loss to the room)
- **Acceptance of one batch.** A batch passes if all four hold:
  - A + A-salt is at most 1 % at the IPC sample
  - C : B is below 1.75 mol % when the quench is complete (sample + 105 min QC turnaround + 30 min quench)
  - the temperature never exceeds 35 °C
  - the 15 °C jacket can hold the temperature throughout
- **Acceptance of a recipe.** At least 99 % of 1000 Monte Carlo draws must pass. Each draw combines:
  - all 10 kinetic and thermal parameters, each with a 15 % standard error (lognormal)
  - a 1 % SD in NaOEt concentration
  - a 1 °C SD in reaction temperature
- **Recipe selection.** It happens in five steps:
  1. A deterministic scan of temperature (14–26 °C), NaOEt equivalents (1.00–1.20) and feed time (120–360 min).
  2. A 200-draw uncertainty screen of 72 candidate recipes.
  3. Selection of the most robust feasible candidate, judged under stressed variation (2 % concentration SD, 2 °C temperature SD).
  4. A check that its cooling-failure peak stays at or below 35 °C.
  5. Confirmation with 1000 fresh, independent draws.

  The sample time is the time that maximises the pass rate under stressed variation.
- **Speed and checks.** All draws are integrated together using implicit BDF with an analytical sparse Jacobian, which makes 1000 batches take about 1 second. Results are checked against a separate full-species `odeint` solver at rtol 1e-10. That check covers species to within 2e-5 mol, temperature to within 3e-4 °C, and element and energy balances. The adiabatic temperature rise is checked against an exact solution.

## Main assumptions

The full list is in `results/RESULTS_SUMMARY.md`. Every input, its source and the reason for the choice are in `INPUTS_AND_SOURCES.md`. The most important are:
- the solution density and Cp are those of the solvent (as in Dynochem)
- the reverse deprotonation is first order in ethanol
- the parameter uncertainties are independent
- QC turnaround is 105 min and the quench takes 30 min
- isolation recovery is 85 %, the median of eight published examples of the same lactamisation [R14]; 75 % (the lowest published value) is the worst case
- the campaign schedule is serial with one contingency batch and takes about 45 calendar days; in the worst case (75 % recovery, one failed batch, slow filtration and drying) it takes about 54 days, still inside the 60-day window
- the cooling-failure case has no heat loss to the surroundings
- the proposed quench (neutralising the remaining base) has not been tested in the laboratory.
