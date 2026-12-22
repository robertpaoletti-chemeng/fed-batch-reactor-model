# Method and decisions

This file explains, how the operating recipe was chosen and why the campaign numbers are what they are. Every number quoted here is produced by `python src/run_all.py` and can be found in `results/`. Reference numbers [R#] are listed in `REFERENCES.md`.

## 1. What "best" means for this project

Tutorial 3 asks each team to choose an operating recipe and to justify what "best" means. Three definitions were considered.

| Definition of best | What it would pick | Why it was not used on its own |
|---|---|---|
| Fastest batch (earliest sample time) | Hot, short feed, more base | Time is not the constraint. The base-case campaign uses about 45 of the 60 days. A faster batch saves hours but gives up margin against failure, and a failed batch costs a 5-day investigation and a replacement batch. |
| Highest pass rate at the design variation (1 % concentration SD, 1 °C temperature SD) | Any of many recipes | It cannot tell the good recipes apart. 32 of the 72 screened candidates meet the 99 % target, and many pass every one of the 200 screen draws. A 100 % pass rate cannot be ranked. |
| **Furthest from failure (chosen)** | The recipe that keeps the highest pass rate when the variation is doubled (2 % concentration SD, 2 °C temperature SD) | — |

The team chose **furthest from failure**: the most robust recipe. The reasons are as follows.

- The campaign has spare time but very little room for failed batches. Each failure costs a full batch plus an investigation.
- The design variation (1 %, 1 °C) is itself an estimate. A recipe that still passes when the variation is doubled will tolerate a worse titration, a poorer temperature controller or kinetics that differ from the fitted values.
- Doubling the variation spreads the outcomes enough to separate recipes that all look perfect at the design variation.

"Best" is then applied as a fixed rule (`studies.SELECTION_RULE`), in this order:

1. **Feasible.** At least 99 % of the screen draws pass at the design variation, at the chosen sample time.
2. **Safe.** If cooling fails at half feed and nobody notices, the peak temperature caused by the reaction is at most 35 °C.
3. **Most robust.** Among the recipes left, pick the one with the highest pass rate under stressed variation.
4. **Exact ties.** Prefer the larger 1st-percentile cooling margin, then the earlier sample time.

## 2. Why not everything is varied at once

There are too many combinations to simulate everything with 1000 draws. Temperature, equivalents, feed time and sample time alone, at the resolution used here, give about 585 × 100 sample times. With 1000 draws and the two variation levels, that is over 100 million batch simulations.

Instead, the search narrows in stages. Each stage is cheaper per recipe than the next, so the expensive Monte Carlo work is only spent on recipes that already look good.

| Stage | What is varied | Runs | What it does |
|---|---|---|---|
| 1. Deterministic scan | T 14–26 °C (1 °C steps) × NaOEt 1.000–1.200 eq (0.025 steps) × feed 120–360 min (60 min steps) | 585 recipes, each with a normal run and a cooling-failure run | Maps the feasible region: when the IPC is met, when the impurity limit is reached, whether the jacket can cope, and the peak after a cooling failure (`condition_scan.png`) |
| 2. Monte Carlo screen | 72 candidates inside the feasible region: T 18–24 °C × 1.025–1.10 eq × feed 180/240/300 min | 72 × 200 draws × 2 variation levels = 28,800 batches | Applies the selection rule in section 1 |
| 3. Confirmation | The selected recipe only | 1000 new draws with a different random seed | Checks that the choice was not luck. Result: 1000/1000 pass (95 % Wilson interval 99.6–100 %) |
| 4. Stress tests of the selected recipe | One factor at a time: Keq convention, density, Cp, UA, coolant temperature, agitator power, water, QC delay, feed-time error, tolerance on concentration and temperature | 1000 draws per case | Shows the recipe does not depend on any single assumption |

Using a new seed in stage 3 matters. The screen picks the best of 72 candidates, so its winner is slightly flattered by chance. Re-testing with draws the selection never saw removes that bias.

Some inputs are not varied, because the brief fixes them or they do not affect the chemistry:
- 100 mol of A
- 400 L of solvent in the reactor and 100 L in the feed
- feed at 25 °C
- the acceptance limits.

Others are fixed planning values that are tested afterwards rather than optimised:
- QC turnaround 105 min (tested 0–8 h late)
- quench 30 min
- isolation recovery (tested 75–97 %).

## 3. How the selected recipe came out, and why it makes physical sense

The rule selects **22 °C, 1.05 eq NaOEt, 300 min feed, IPC sample at 430 min**. The next candidates in the screen are as follows.

| T °C | eq | Feed min | Sample min | Pass, stressed | Pass, design |
|---|---|---|---|---|---|
| **22** | **1.05** | **300** | **430** | **96.0 %** | **100 %** |
| 22 | 1.05 | 240 | 370 | 95.5 % | 100 % |
| 23 | 1.05 | 300 | 390 | 95.0 % | 100 % |
| 23 | 1.05 | 240 | 330 | 94.5 % | 100 % |
| 23 | 1.05 | 180 | 280 | 94.0 % | 100 % |

Two points should be read with this table.

- **The top candidates are close, so the choice was checked further.** With 200 draws one draw is 0.5 %, so the top few are within Monte Carlo noise of each other. That is why stages 3 and 4 exist. The selected recipe passes 1000/1000 fresh draws and 999/1000 with constant Keq. Alternative tie-breaking rules were tried while developing the method. A rule that preferred the lowest temperature within 2 % of the best picked 21 °C, which passed only 946/1000 with constant Keq. A rule that preferred the largest cooling margin picked 23 °C / 1.025 eq, which passed only 988/1000 on confirmation. Both were rejected because their winners failed these checks.
- **The choice makes chemical sense.** It is a compromise between three effects.
  - **Lower temperature.** R1 and R2 slow down, so the IPC is reached later. Under temperature variation the slowest draws can miss the IPC at the sample time.
  - **Higher temperature.** R3, the impurity reaction, has a high activation energy (87.9 kJ/mol), so it speeds up faster than the main reactions. The impurity window shrinks, and the peak after a cooling failure rises.
  - **Equivalents.**
    - 1.025 eq leaves too little excess base. With a 1–2 % error in concentration, some draws are under-charged and the IPC is not met.
    - 1.075 eq or more leaves more excess NaOEt, which drives R3.
    - 1.05 eq sits between the two.
  - **300 min feed.** A slower feed means less unreacted base builds up. This gives a lower cooling-failure peak (29.3 °C nominal, against the 35 °C limit) and a lower cooling duty.

## 4. How the sample time is chosen without re-running the model

Each Monte Carlo draw is simulated once, to a long horizon. Two times are recorded for every draw:
- **t_IPC**: the first time A + A-salt falls to 1 % or below
- **t_imp**: the first time C : B reaches 1.75 %.

For any proposed sample time ts, a draw passes if:
- t_IPC ≤ ts (the IPC passes at the sample)
- t_imp > ts + 105 + 30 min (the impurity is still below the limit when the quench is complete)
- its temperature and cooling checks pass.

So the pass rate at every sample time from the end of the feed to the horizon, in 10 min steps, is counted from the same simulations, with no extra integration. This is the pass-rate curve in `pass_vs_sample_time.png`.

The sample time is then chosen in the same "furthest from failure" sense.
- The pass rate under stressed variation rises as the slow draws meet the IPC, then falls as the fast draws approach the impurity limit by the quench.
- Its maximum, at 430 min, is the most robust sample time.
- It must also give at least 99 % at the design variation (it gives 100 %).
- The earliest sample that meets 99 % at the design variation is 380 min. The extra 50 min was chosen deliberately, because it moves the sample away from the IPC edge, where most stressed failures occur.
- The nominal window is wide: the IPC is met at 331 min and the impurity limit is not reached until 1035 min.

## 5. How the model is solved (not a black box)

**Equations.** The model uses three reactions with Arrhenius rate constants referenced to 25 °C [R21, R32]:
- R1: A + NaOEt ⇌ A-salt + EtOH (reverse rate k1f/Keq × [A-salt][EtOH], with Keq following van't Hoff)
- R2: A-salt → B + NaCl
- R3: B + NaOEt → C-salt.

The feed adds NaOEt and ethanol at a constant rate. Volume is total mass divided by density. These are the standard semibatch mole balances [R21].

**Reduced states.** Only A, A-salt and C are integrated, plus the temperature in the cooling-failure case. The other species follow exactly from conservation:
- B = 100 − A − A-salt − C
- NaOEt = fed − (100 − A) − C
- EtOH = initial + fed + (100 − A).

This removes redundant equations without any approximation. `src/verification.py` checks it against a separate solver that integrates all eight species.

**Stiff solver.** R2 is fast (half-life about 0.6 min) and R3 is slow (hours), so the equations are stiff. They are integrated with the implicit BDF method [R25] at rtol 1e-6, with an analytical Jacobian. All 1000 draws are stacked into one system with a block-diagonal sparse Jacobian, so 1000 batches take about a second.

**Checks.** The run stops if any of these fails:
- agreement with the 8-species reference solver at rtol 1e-10 (species within 2e-5 mol)
- sodium, chlorine, organic and total mass balances
- the energy balance
- the exact adiabatic temperature rise
- exact analytical solutions for first-order and second-order batch reactions
- an equilibrium that reproduces Keq = 22 exactly
- the pH of pure water (7.000) from a fast recombination rate.

**Temperature.**
- In normal operation the temperature is prescribed (Tutorial 3), and the jacket duty needed is checked against what a 15 °C jacket can remove.
- In the cooling-failure case the energy balance is integrated in full. It includes:
  - the heat of the three reactions
  - the sensible heat of the feed
  - the agitator power
  - jacket heat removal until the failure.

## 6. Isolation recovery: why 85 %, and the worst case

The only published data for isolating this type of product come from eight worked examples of the same base-mediated lactamisation [R14]. Their isolated yields range from 75 % to 97 %, with a median of 85 %. The plan uses 85 % for three reasons.

- **It is measured, not estimated.** A stage-by-stage estimate (1 % stopping, 6 % filtration, 2 % washing, 1 % drying, giving 90.3 %) is plausible, but none of those stage losses has a published value behind it.
- **The median is the central value of the data.** It is not affected by the single highest or lowest example.
- **The first batch of a campaign often gives a lower yield.** Material is left behind in clean equipment [R31], so planning on the more favourable figure would be optimistic.

In the Isolation spreadsheet, the separation stage carries the additional loss: 11.5 % in place of 6 %, since mother-liquor losses during filtration are the largest loss in a crystallisation. The total is then 85 %.

| Case | Recovery | Batches for 56 kg | Batches scheduled | Calendar days |
|---|---|---|---|---|
| Base case | 85 % (median) | 4 (61.7 kg) | 5 (one contingency) | 44.9 |
| Base case, isolation overlapped with the next reaction | 85 % | 4 | 5 | 41.8 |
| Worst case, serial | 75 % (lowest published) | 5 (68.0 kg) | 6 (one failure) | **53.7** (fits, 6.3 days spare) |
| Worst case, isolation overlapped | 75 % | 5 | 6 | 48.7 |
| Worst case plus a second failure, serial | 75 % | 5 | 7 | 63.7 (over by 3.7) |
| Worst case plus a second failure, overlapped | 75 % | 5 | 7 | 57.6 (fits) |

The worst case combines every unfavourable value at once:
- the lowest published recovery
- one failed batch, with a 5-day investigation, replaced by the planned contingency batch
- filtration taking twice as long (8 h)
- drying at the top of the reported range (24 h) [R13].

Run serially, this fits in 60 days with 6.3 days to spare.

One failure was chosen because it matches the single contingency batch in the plan. More than one failure in six batches has a probability of about 0.1 % at a 99 % pass rate. Even that case is covered. Serially it would take 63.7 days. The reactor and the filter-dryer are separate equipment, however. If the next batch is charged while the previous batch is being isolated, it takes 57.6 days.

The plan is therefore:
- run serially, which is simpler
- switch to overlapped operation if a second batch fails.

## 7. Why 60 days, when production alone takes about 9 days

Run continuously, the production batches take only about 9 days. The 60-day window in the brief is for the whole GMP campaign, and most of that time is not reaction:
- release testing of incoming materials, including Karl Fischer water [R9, R36]
- verification of the equipment qualification [R9, R18]
- an initial clean with cleaning verification [R10]
- investigation of any failed batch [R9]
- a final clean to a low limit, because C is genotoxic [R11]
- release testing of the last batch [R9].

Work is also planned on a 5-day week, 24 h a day [R27]. The calendar (`item2_campaign_calendar.csv`, `campaign_gantt.png`) adds up to 45 days for the base case.

## 8. Why the quench is acetic acid

The reaction only stops when ethoxide is removed. Acetic acid (pKa 4.76) is a far stronger acid than ethanol (pKa about 16) [R6], so it protonates all the remaining base:
- the excess NaOEt
- the sodium salt of A
- the sodium salt of C.

R1 and R3 therefore stop, and C : B is fixed at its value at the quench. Neutralising a sodium ethoxide reaction with acid before work-up is standard practice [R26, R37].

The amount is 120 % of the largest base inventory found in the 1000 draws, about 10.4 mol (0.63 kg). The temperature rise is below 1 °C, even using the heat of neutralisation of a strong acid as an upper bound [R6]. The published examples of this lactamisation quench with water [R14]. Acid is preferred here because water converts ethoxide only to hydroxide, which is still a base.
