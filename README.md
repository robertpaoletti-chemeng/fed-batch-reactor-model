# Fed-batch reactor model for a pharmaceutical reaction

Python model of a fed-batch reactor making 56 kg of a drug intermediate by a base-promoted ring closure. It picks the reactor and operating recipe, tests the recipe with 1,000 Monte Carlo batches, and checks what happens if the cooling fails.

## Key results

| | |
|---|---|
| **Recipe** | 22 °C, 1.05 equivalents of sodium ethoxide, fed over 300 minutes |
| **Reactor** | AE630 glass-lined vessel, filled to 58% of its 912 L maximum |
| **Robustness** | 1,000 of 1,000 simulated batches met the purity and temperature limits |
| **Safety** | Cooling failure at half feed peaks at 29 °C, against a 35 °C limit |
| **Campaign** | About 45 days, inside the 60-day window |

![Cooling failure](results/cooling_failure.png)

**Team:** Robert Paoletti, Edurne Gurrutxaga Izquierdo, Paolo Ozella and Thomas Phelan. Third-year Reaction Engineering project, University College Dublin, autumn 2026.

## My role

I led the modelling and did most of the writing-up:

- **Code:** developed about 90% of it, with AI assistance, and put together every submitted version. This covers the reactor model, recipe selection, Monte Carlo batches and cooling failure study
- **Dynochem and isolation:** prepared the Dynochem heat transfer data and built the isolation spreadsheet
- **Report:** wrote the first eight drafts, and was responsible for Sections 1, 2, 3, 5 and 12 and the appendices in the final version

My teammates' contributions are listed in Table 17 of the [team report](report/team_report.pdf).

**Use of AI:** the code was written with help from Claude and ChatGPT, using the team's inputs, equations and assumptions. The report lists how each tool was used and how the output was checked.

---

## Project structure

| Path | What it holds |
|---|---|
| `src/run_all.py` | Runs everything in order and writes `results/` |
| `src/model.py` | Chemistry, material and energy balances, heat transfer and the batch solver |
| `src/studies.py` | Recipe screening, Monte Carlo batches, sensitivity and cooling failure studies |
| `src/equipment_campaign.py` | Vessel choice, mixing check, isolation and campaign plan |
| `src/verification.py` | Checks against exact solutions and a separate solver |
| `src/plots.py`, `src/report.py` | Figures and written summaries |
| `data/` | Isolation spreadsheet read by the code. The native Dynochem files are not included |
| `docs/` | Method, inputs with their sources, and references |
| `report/team_report.pdf` | Full team report |
| `results/` | Figures, tables, results summary and operator instructions |

## Getting started

Needs Python 3.10 or newer. From this folder:

```
pip install -r requirements.txt
python src/run_all.py --main
```

`--main` takes about 30 seconds. Leave it out to repeat the full recipe screen as well.

## Method

- **Chemistry.** Three reactions are modelled:
  - R1: A + NaOEt ⇌ A-salt + EtOH (reversible; the reverse reaction includes ethanol)
  - R2: A-salt → B + NaCl
  - R3: B + NaOEt → C-salt

  Rate constants follow Arrhenius from 25 °C. Keq changes with temperature by van't Hoff, using ΔH1 = −51 kJ/mol. The alternative, a constant Keq = 22, is reported as a sensitivity. All eight species are tracked, including NMP and ethanol. Volume is calculated as total mass divided by solution density.
- **Normal operation.** The reactor temperature is controlled (prescribed). At every instant the code checks that a jacket at 15 °C could remove the heat. UA is interpolated between the Dynochem 2.1.1 values at the initial and final fills, and warming of the coolant along the jacket is included.
- **Cooling failure.** The jacket runs at 15 °C from the start. Cooling is lost when half the NaOEt has been fed, then the full energy balance applies with the feed and agitator still running. The code reports three things:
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

- the solution density and Cp are those of the solvent (as in Dynochem)
- the reverse deprotonation is first order in ethanol
- the parameter uncertainties are independent
- QC turnaround is 105 min and the quench takes 30 min
- isolation recovery is 85 %, the median of eight published examples of the same lactamisation [R14]; 75 % (the lowest published value) is the worst case
- the campaign schedule is serial with one contingency batch and takes about 45 calendar days; in the worst case (75 % recovery, one failed batch, slow filtration and drying) it takes about 54 days, still inside the 60-day window
- the cooling-failure case has no heat loss to the surroundings
- the proposed quench (neutralising the remaining base) has not been tested in the laboratory.
