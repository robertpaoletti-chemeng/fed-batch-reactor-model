# Inputs, sources and justification

This file lists every input to the model and says where its value comes from. The reference numbers are listed in full in `REFERENCES.md`. The sources fall into four types:

- **Brief:** the value is specified in the project brief or Tutorial 3 [R1].
- **Data:** the value comes from a handbook, a journal, a patent or a supplier specification.
- **Calculated:** the value is derived from other inputs.
- **Assumption:** the value is a planning or engineering estimate. Its effect on the results is tested by the sensitivity study shown.

## Chemistry and kinetics

| Input | Value | Type | Source and justification |
|---|---|---|---|
| Rate constants at 25 °C | k1f = 173.3 L mol⁻¹ min⁻¹; k2 = 0.0206 s⁻¹ (1.236 min⁻¹); k3 = 0.0039 L mol⁻¹ min⁻¹ | Brief | Kinetic table [R1] |
| Activation energies | 32.6, 93, 87.9 kJ mol⁻¹ | Brief | [R1]; Arrhenius form referenced to 25 °C [R21, p. 93; R31] |
| Keq at 25 °C | 22 | Brief | [R1] |
| Temperature dependence of Keq | van't Hoff with ΔH1 = −51 kJ mol⁻¹ | Team decision | Tutorial 3 suggests equal forward and reverse Ea, which gives constant Keq. The team uses the van't Hoff equation [R21] so that the reverse rate is consistent with the reaction enthalpy given in the brief. Constant Keq is run as a sensitivity: 999/1000 draws pass, so the recommendation does not depend on this choice |
| Reverse deprotonation rate | k1r[A_salt][EtOH], with k1r = k1f/Keq | Brief | Elementary rate law (Tutorial 3, slide 6) [R1, R21] |
| Reaction enthalpies | −51, −132, −86 kJ mol⁻¹ | Brief | [R1] |
| Molecular weights | A 220 g mol⁻¹; others from atomic weights | Brief / data | MW of A from [R1]; atomic weights from [R6]. B is A minus HCl, which closes every reaction mass balance (checked) |
| Parameter uncertainty | 15 % relative SD on all 10 parameters, independent lognormal | Brief / assumption | 15 % standard error [R1, item 5]. Lognormal keeps every parameter positive and has mean 1. The brief gives no correlations, so the parameters are treated as independent |

## Materials and physical properties

| Input | Value | Type | Source and justification |
|---|---|---|---|
| A charged per batch | 100 mol (22.0 kg) | Brief | Technical note 5 [R1] |
| Solvent volumes | 400 L reactor, 100 L feed, 60/40 v/v NMP/ethanol at 25 °C | Brief | Technical notes 2, 3 and 5 [R1] |
| NMP density | 1.026 kg L⁻¹ | Data | 1.028 kg L⁻¹ at 298.15 K [R4]; specific gravity 1.027 [R29]. The 0.2 % difference has no effect on the results. The value used reproduces the Dynochem masses [R2] |
| Ethanol density | 0.786 kg L⁻¹ | Data | 0.785 kg L⁻¹ at 25 °C [R3] |
| Solution density | 0.930 kg L⁻¹, constant | Data / assumption | Additive volumes of the two solvents [R17]. The brief allows solvent-dominated properties [R1]. Volume = total mass / density, so dissolved species add volume (Tutorial 3, slide 5). Sensitivity of ±5 %: at least 99.8 % of draws pass |
| Solution Cp | 1.897 kJ kg⁻¹ K⁻¹ | Data / assumption | Mass-weighted mixing rule [R17], with ethanol at 2.44 kJ kg⁻¹ K⁻¹ [R3; NIST cross-check 112.3 J mol⁻¹ K⁻¹, R37] and NMP at 1.62 kJ kg⁻¹ K⁻¹. The NMP literature value is 1.677 kJ kg⁻¹ K⁻¹ [R4], which would give 1.935 for the mixture (+2 %). The value entered in Dynochem [R2] is kept for consistency with the UA values. The literature-Cp case changes the cooling-failure peak by 0.2 °C; Cp ±10 % is also tested |
| Viscosity and thermal conductivity (Dynochem inputs) | 1.51 mPa s; 0.15 W m⁻¹ K⁻¹ | Data | NMP 1.67 mPa s and about 0.134 W m⁻¹ K⁻¹; ethanol 1.07 mPa s and 0.167 W m⁻¹ K⁻¹ [R6]. The mixture values lie between those of the pure components |
| Feed temperature | 25 °C | Brief | Solvent is specified at 25 °C [R1] |
| Water in the solvents | Measured and compensated | Data / assumption | Anhydrous grades contain NMP water < 50 ppm [R7] and ethanol water < 30 ppm [R8], about 1.1 mol in total. Technical-grade NMP can contain 400 ppm [R29], which would be about 7 mol. NaOEt reacts with water [R20]. Uncorrected, more than 1.5 mol of water fails the target, so the water content is measured by Karl Fischer titration [R26, R35] and the NaOEt charge increased to match |

## Equipment and heat transfer

| Input | Value | Type | Source and justification |
|---|---|---|---|
| Vessel dimensions and volume limits | AE400 107–564 L; AE630 209–912 L; AE1000 363–1574 L | Data | Vessel database [R2]; AE vessels are built to DIN 28136 in sizes from 63 to 6300 L [R38] |
| Maximum working fill | 75 % of the maximum volume | Assumption | Leaves headspace for thermal expansion, vortexing and the quench addition. AE400 fails this criterion (94 %); AE630 reaches 58 % |
| UA | 495.854 W K⁻¹ at 423.65 L; 589.372 W K⁻¹ at 531.34 L; linear in between | Data | Dynochem at 91 rpm and 21 °C, with SYLTHERM XLT at 15 °C and 4 kg s⁻¹ [R2]. The Dynochem runs were made at 21 °C; at the selected 22 °C the solvent viscosity and UA change by well under 1 %, far inside the tested range. Sensitivity of ±20 %: 100 % of draws pass |
| Agitator speed and power | 91 rpm; 142.96 W, all dissipated as heat | Data | [R2]. A +50 % sensitivity is tested |
| Coolant inlet temperature | 15 °C | Brief | Item 8 [R1], and the Dynochem basis. Taken as the coldest jacket supply in normal operation. Sensitivity of 14–16 °C |
| Coolant flow and Cp | 4 kg s⁻¹; 1.75 kJ kg⁻¹ K⁻¹ | Data | Flow from [R2]; Cp about 1.76 at 15 °C [R5]. Used to allow for the coolant warming along the jacket |
| Mixing times | 5.5 s (initial fill), 7.9 s (final fill) | Data | [R2]. Compared with the reaction half-lives [R23]; the feed point is set sub-surface near the impeller |

## Operation and quality

| Input | Value | Type | Source and justification |
|---|---|---|---|
| IPC limit, impurity limit, temperature limit | A ≤ 1.0 %; C : B < 1.75 mol %; T ≤ 35 °C | Brief | [R1] |
| IPC analyte | A + A_salt | Assumption | HPLC samples are diluted and acidified, which converts the sodium salt back to A. This is the conservative choice. The quench does the same at the end of the reaction |
| QC turnaround | 105 min = 60 min HPLC + 45 min transport, queue and review | Brief / assumption | 60 min is the brief minimum [R1]. The 45 min is a planning allowance. QC-delay study: with the post-sample cooling step, the result can be 2 h late |
| Quench | Acetic acid, 120 % of the largest base inventory (about 10 mol, 0.63 kg), added within 30 min of the QC result | Data / calculated | Acid neutralisation stops base-mediated reactions [R26]; sodium ethoxide reactions are routinely neutralised with acid before work-up [R36]. Acetic acid (pKa 4.76, against about 16 for ethanol [R6]) protonates NaOEt, the salt of A and the salt of C, so R1 and R3 stop and C : B is fixed. The temperature rise is below 1 °C [R6]. Analogous lactamisations are quenched with water [R14]; acid is preferred here because water only partly converts ethoxide to hydroxide |
| Temperature control in normal operation | Set-point held throughout, duty checked against the jacket | Brief | Tutorial 3, slides 4 and 5: Tr(t) is prescribed in normal operation and integrated only for the cooling failure [R1, R21] |
| Cooling-failure scenario | Jacket at 15 °C until half the NaOEt is fed, then no cooling; feed and agitator continue; no heat loss | Brief / assumption | Item 8 [R1]. Treating the loss as adiabatic and reporting the peak from accumulated reagent follows the standard thermal-safety assessment (MTSR) [R22] |
| Design variation | NaOEt concentration SD 1 %; temperature SD 1 °C | Assumption | Concentration is set by titration of a solution of ≥ 95 % assay [R20]; temperature by a jacket controller. Item 6 shows that 1.5 % and 1.5 °C are the largest values tolerated |
| Acceptance target | ≥ 99 % of draws pass | Team decision | Tutorial 3 asks each team to choose an acceptable failure level ("Six Sigma" as a keyword) [R34]. With 4 batches, all pass with probability 0.99⁴ = 96 %, and the contingency batch covers a single failure. 1000 draws cannot demonstrate failure rates near the Six Sigma level (3.4 per million) |
| Recipe selection | See `studies.SELECTION_RULE` | Method | Feasibility, then the cooling-failure peak, then the highest pass rate under stressed variation (2 %, 2 °C). The selected recipe is confirmed with 1000 new draws |

## Isolation and campaign

| Input | Value | Type | Source and justification |
|---|---|---|---|
| Product target, campaign limit, validation batches | 56 kg isolated B; 2 months (60 days), including qualification before and cleaning after; at least 3 validation batches | Brief | Item 2 and Tutorial 3, slide 4 [R1]. Conforming validation batches count towards the 56 kg |
| Isolation route | Quench, transfer into water (drown-out crystallisation), filtration at 0–5 °C, water wash, vacuum drying at about 50 °C | Data / analogue | B is a piperidin-2-one of the type found in apixaban [R16]. Equivalent lactamisations isolate the product by water quench, crystallisation, cold filtration and drying at about 50 °C, with yields of 75–97 % (median 85 %) and HPLC purity of 97.5–99.6 % [R14]. Drown-out of NMP solutions [R26] |
| Isolation recovery | 85 %: 1 % stopping and transfer, 11.5 % separation (filtration and mother-liquor loss), 2 % washing, 1 % drying | Data / analogue | Median of the eight published isolated yields for the same lactamisation, 75–97 % [R14]. A stage-by-stage estimate (1 %, 6 %, 2 %, 1 %, giving 90.3 %) has no published value behind each stage, so the overall figure is anchored to the measured median instead, and the extra loss is placed in the separation stage, where mother-liquor losses occur. Holdup and transfer losses are expected in API yields [R30]. Four batches need at least 77 % recovery |
| Worst-case recovery | 75 % | Data | Lowest published yield [R14]. Five batches are then needed |
| Worst-case failures | 1 failed batch, investigated (5 working days) and replaced | Assumption | Matches the one contingency batch in the plan. At a 99 % pass rate, more than one failure in six batches has a probability of about 0.1 %; that case is also reported (63.7 days serial, 57.6 days overlapped) |
| Worst-case isolation times | Filtration 8 h; drying 24 h | Data / assumption | Drying times of up to 12–24 h are reported [R13]; filtration doubled from the base case as an allowance for slow filtration of fine crystals |
| Isolation overlapped with the next reaction | Used only as the fallback | Calculated | The reactor and the filter-dryer are separate equipment; the slower stage sets the pace. Worst case: 53.7 days serial, 48.7 days overlapped; with a second failure, 63.7 and 57.6 days |
| Isolation times | Separation 4 h, washing 1 h, drying 8 h, packing 0.5 h | Data / analogue | Filtration and washing [R12]; drying [R13]; drying temperature [R14] |
| Transfer rate | 10 L min⁻¹ | Assumption | Within the range of process pumps [R19] |
| Charging and checks | Line checks 30 min; solvent fill at 10 L min⁻¹; charging A 30 min; dissolution 30 min | Assumption | Planning allowances; documented checks are required [R10]. |
| Pre-feed cooling | Calculated, 9.6 min from 25 to 22 °C | Calculated | Analytical solution of the energy balance (checked numerically) |
| Routine cleaning | 285 min per batch | Assumption | API reactor cleaning sequence [R15]; cleaning must be validated [R10] |
| GMP calendar activities | Material release 5 days; qualification check 5 days; initial clean and verification 2.3 days; investigation of a failed batch 5 days; final clean and cleaning validation 3.3 days; release of the last batch 5 days (working days) | Assumption | Each activity is required by ICH Q7 [R9] and the cleaning guidance [R10]. Installation verification takes about 5 days [R18]. Cleaning limits are low because C is genotoxic [R11]. The durations are planning estimates |
| Working pattern | 24 h per day, 5 days per week | Assumption | Shift-work guidance [R27] |
| Contingency | 1 extra batch | Assumption | Covers one failed batch at the 99 % pass rate. With 5 batches scheduled, the probability that more than one fails is about 0.1 % |

## Numerical methods

| Item | Choice | Source |
|---|---|---|
| Integrator | Implicit BDF (`scipy.integrate.solve_ivp`, method 'BDF') with an analytical sparse Jacobian; rtol 1e-6; maximum step 30 min | [R25]. The integration method is specified rather than left at the default (Tutorial 3, slide 5) |
| Verification | Independent odeint solution at rtol 1e-10; element and energy balances; exact solutions for first-order and second-order batch reactions; equilibrium constant; pH of water; adiabatic temperature rise | Tutorial 3, slide 3 [R1]; recombination rate constant [R28]; Kw [R6] |
| Confidence interval | Wilson score interval, 95 % | [R24] |
| Sensitivity ranking | Spearman rank correlation | [R33] |
| Monte Carlo method | Random sampling of the uncertain inputs, each draw simulated in full | [R32] |
| Random numbers | NumPy `default_rng` with fixed seeds, recorded in `summary.json` | Reproducible results |
| Run time | Main results in about 30 s of computation; tables and figures excluded | Tutorial 3, slide 3 [R1] |
