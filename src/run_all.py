# run_all.py is the main script used to run the full reactor simulation 
# The code is split into separate files to keep the calculations organised and make it easier to check or change individual parts.

# model.py contains the reactor equations, reaction kinetics, heat transfer and numerical solver. 
# The other files use this model to carry out the different calculations required by the project.

# verification.py checks that the numerical model is solving correctly.
# studies.py compares operating conditions, selects a suitable recipe and runs the uncertainty and cooling-failure studies.
# equipment_campaign.py calculates the equipment requirements and production schedule.

# Once the calculations are complete, plots.py creates the graphs and report.py writes the results summaries.

# run_all.py links these files together using imports and calls their functions in the required order. Some calculations are run in parallel to reduce the total computation time.

# The input values and assumptions are documented in the Markdown files, while the isolation data is stored in the data folder.
# The calculated results are saved in the results folder.

# Run the complete model using:
    # python run_all.py

"""Group 6, CHEN30010 Autumn 2026: generate all computational results for brief items 4 to 8,
together with the supporting equipment and campaign calculations for items 2 and 3.

Usage:
    python run_all.py                 all results, including the screen that selects the recipe
    python run_all.py --main          main results for the selected recipe (about 30 s of computation)
    python run_all.py --quick         fewer Monte Carlo draws, for testing only
    python run_all.py --workers 4     limit the number of processor cores used

Results are written to ./results, which is replaced on each run. The main findings are
summarised in results/RESULTS_SUMMARY.md.
"""
# The model runs several simulations in parallel to reduce computation time.
# Limiting numerical libraries to one thread per process avoids slowing
# down the computer by using too many threads at once.
# This must be done before importing NumPy.
import os

for _var in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_var, '1')

# Import all the tools for command-line options, saving files, timing the run and recording the Python environment
import argparse
import json
import platform
import sys
import time
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import scipy

# Import the separate project modules that are needed.
# These contain the calculations called by this main script.
import model as M
import studies as S
import equipment_campaign as E
import verification as V
import report

# This file is used as the location as a starting point for the input and output folders.
HERE = Path(__file__).resolve().parent.parent   # repository root (holds data/ and results/)

# As NumPy values cannot always be saved directly as JSON, they are converted to standard Python types.
def _json_default(x):
    """Convert NumPy types so that the results can be written as JSON."""
    if isinstance(x, np.generic):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, Path):
        return str(x)
    raise TypeError(type(x))

# Save structured results in JSON format so they can be used again without rerunning the model.
def dump_json(path, data):
    path.write_text(json.dumps(data, indent=2, default=_json_default, allow_nan=True), encoding='utf-8')


def write_csv(path, rows):
    """Write a list of dicts to a CSV file, using the union of keys as columns."""
    import csv
    if not rows:
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


# The range of IPC sampling times that still meets the required pass probability is then found.
def _sample_window(bst, sample_min, target=S.PASS_TARGET):
    """Earliest and latest sample times around the chosen one at which the pass target is still met."""
    times, curve = bst['times'], bst['curve']
    i = int(np.argmin(np.abs(times - sample_min)))
    if curve[i] < target:
        return None
    lo = hi = i
    while lo > 0 and curve[lo - 1] >= target:
        lo -= 1
    while hi < len(times) - 1 and curve[hi + 1] >= target:
        hi += 1
    return dict(earliest=float(times[lo]), latest=float(times[hi]))

# This function controls the complete workflow, from choosing run settings to saving the results
def main():
    """Run every study and write the results folder."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--output', default=str(HERE / 'results'))
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--main', action='store_true',
                    help='main results only: evaluate the selected recipe without re-running the recipe screen')
    ap.add_argument('--quick', action='store_true', help='fewer draws; for testing only')
    ap.add_argument('--no-plots', action='store_true')
    ap.add_argument('--isolation', default=str(HERE / 'data' / 'Isolation spreadsheet.xlsx'))
    args = ap.parse_args()

    n_conf = 300 if args.quick else 1000          # draws for every reported Monte Carlo result
    n_screen = 100 if args.quick else 200         # draws per candidate in the recipe screen
    out = Path(args.output)
    # Files from a previous run are overwritten rather than the folder being deleted: on Windows a
    # folder that is open in an editor or being synced by OneDrive cannot be removed.
    out.mkdir(parents=True, exist_ok=True)
    settings = M.Settings()
    const = replace(settings, equilibrium='constant')
    clock = {}
    t_start = time.perf_counter()

    def lap(name, t0):
        clock[name] = round(time.perf_counter() - t0, 2)
        print(f'  {name}: {clock[name]} s', flush=True)

    def task(func, *a, **k):
        return (func, a, k)

    print(f'Group 6 AE630 model - running all studies on {args.workers} worker process(es)', flush=True)

    # Stage 1: numerical verification, condition scan (item 4b) and the candidate screen (items 4b, 5).
    # An AssertionError in verification stops the run before any results are written.
    t0 = time.perf_counter()
    scan_tasks = [task(S._scan_one_feed, (f, settings)) for f in S.SCAN_FEED]
    screen_tasks = [] if args.main else [task(S._screen_one, (T, e, f, n_screen, 20261110, settings))
                                         for f in S.CAND_FEED for T in S.CAND_T for e in S.CAND_EQ]
    res1 = S.run_tasks([task(V.run, M.Recipe(), settings)] + scan_tasks + screen_tasks, args.workers)
    checks = res1[0]
    scan = [row for part in res1[1:1 + len(scan_tasks)] for row in part]
    screen = res1[1 + len(scan_tasks):]
    ranked = sorted([r for r in screen if r['feasible']], key=lambda r: -r['stressed_pass_at_robust_sample'])
    if args.main:
        recipe, chosen_row = M.Recipe(), None       # defaults hold the recipe selected by the full run
    else:
        recipe, chosen_row = S.select_recipe(screen, scan)
    lap('verification, condition scan' + ('' if args.main else ' and recipe screen'), t0)

    # Stage 2: every study of the selected recipe, run in parallel
    t0 = time.perf_counter()
    jobs = {
        'confirm': task(S.confirm, recipe, settings, n=n_conf),
        'confirm_const': task(S.confirm, recipe, const, n=n_conf),
        'nominal': task(S.nominal_run, recipe, settings),
        'nominal_const': task(S.nominal_run, recipe, const),
        'sens': task(S.sensitivity_ranking, recipe, settings, n=n_conf),
        'feed_time': task(S.feed_time_variation, recipe, settings, n=n_conf),
        'failure': task(S.failure_study, recipe, settings, n=n_conf),
    }
    for kin, n_tol in ((S.KINETIC_CV, n_conf),) + (() if args.main else ((0.0, n_conf // 2),)):
        for sT in S.TOL_T:
            for sc in S.TOL_CONC:
                jobs[('tol', kin, sT, sc)] = task(S._tol_one, (recipe, sc, sT, kin, n_tol, 20261112, settings))
    for case in S.PROPERTY_CASES:
        jobs[('prop', case[0])] = task(S.property_sensitivity, recipe, settings, n=n_conf, cases=(case,))
    for w in (0.0, 1.0, 1.5, 2.0, 3.0, 5.0):
        jobs[('water', w)] = task(S.water_tolerance, recipe, settings, n=n_conf, water_mol=(w,))
    for opt in S.POST_SAMPLE_OPTIONS:
        jobs[('post', opt)] = task(S.post_sample_action_study, recipe, settings, n=n_conf, options=(opt,))
    for delay in (5.0, 15.0, 30.0, 60.0):
        jobs[('delay', delay)] = task(S.detection_delay_study, recipe, settings, delays=(delay,), n=n_conf)
    keys = list(jobs)
    done = dict(zip(keys, S.run_tasks([jobs[k] for k in keys], args.workers)))
    lap('studies of the selected recipe', t0)

    # Check that the selected recipe meets the required pass target using a fresh set of simulations.
    # If the target is not met, stop the run rather than accepting an unsuitable recipe.
    m, vals, ok, conf = done['confirm']
    tried = [dict(recipe=asdict(recipe), **conf)]
    if not conf['meets_target']:
        raise RuntimeError('The selected recipe did not meet the target with fresh draws: ' + str(conf))
    _, _, _, conf_const = done['confirm_const']
    res_nom, window = done['nominal']
    window_const = done['nominal_const'][1]
    sens_rows, m5, vals5, item5 = done['sens']
    feed_rows = done['feed_time']
    cases, timing, fmc = done['failure']
    tol = [done[k] for k in keys if isinstance(k, tuple) and k[0] == 'tol']
    prop_rows = [done[k][0] for k in keys if isinstance(k, tuple) and k[0] == 'prop']
    water_rows = [done[k][0] for k in keys if isinstance(k, tuple) and k[0] == 'water']
    post_rows = [done[k][0] for k in keys if isinstance(k, tuple) and k[0] == 'post']
    delay_rows = [done[k][0] for k in keys if isinstance(k, tuple) and k[0] == 'delay']

    dist = S.distribution_summary(vals, m, ok, recipe)
    bst_new = S.best_sample_time(m, recipe)
    limits = S.tolerable_limits(tol)
    qc_rows, qc_max_h = S.qc_delay_study(m, recipe)
    post_best = S.recommend_post_sample(post_rows)
    # Nominal batch run exactly as the operator instructions say: hold, sample, then the post-sample
    # temperature step. Used for the species table at the key times (item 4).
    b_rec = S.make_batch(recipe)
    res_rec = M.simulate(b_rec, recipe.quench_complete_min + 60, settings,
                         temperature_fn=S.post_sample_profile(b_rec, recipe, post_best['post_sample_T_C'],
                                                              post_best['ramp_min']),
                         extra_times=(recipe.sample_min, recipe.qc_result_min, recipe.quench_complete_min))
    key_times = [('start of feed', 0.0), ('end of feed', recipe.feed_min), ('IPC sample', recipe.sample_min),
                 ('QC result', recipe.qc_result_min), ('quench complete', recipe.quench_complete_min)]
    key_rows = []
    for label, t in key_times:
        i = int(np.argmin(np.abs(res_rec['t'] - t)))
        row = dict(event=label)
        vol = float(res_rec['volume'][i, 0])
        row.update(time_min=float(res_rec['t'][i]), T_C=float(res_rec['T'][i, 0]), volume_L=vol)
        for sp in ('A', 'A_salt', 'B', 'C_salt', 'NaOEt', 'EtOH', 'NaCl'):
            n = float(res_rec['species'][sp][i, 0])
            row[f'{sp}_mol'] = n
            row[f'{sp}_mol_L'] = n / vol
        row['IPC_A_plus_salt_percent'] = float(M.ipc_percent(res_rec)[i, 0])
        row['C_to_B_mol_percent'] = float(M.impurity_percent(res_rec)[i, 0])
        key_rows.append(row)
    fail_nominal = {k: S.summarise_failure(v) for k, v in cases.items()}
    fail_mc = S.summarise_failure_mc(fmc)
    delay_rows.append(dict(detection_delay_min='not detected', NaOEt_fed_percent=100.0,
                           reaction_peak_C=fail_nominal['brief_15C_jacket_until_failure']['reaction_peak'],
                           reaction_peak_p99_C=fail_mc['reaction_peak']['p99'],
                           max_by_planned_end_C=fail_nominal['brief_15C_jacket_until_failure']['max_by_planned_end'],
                           max_by_planned_end_p99_C=fail_mc['max_by_planned_end']['p99'],
                           draws_over_35C_by_planned_end=fail_mc['over_35C_by_planned_end']))

    # Items 2 and 3: equipment, quench, isolation and campaign
    vessels = E.vessel_check(recipe)
    dyn = E.dynochem_min_feed_time(recipe)
    mixing = E.mixing_check(recipe)
    min_feed_python = min((row['feed_min'] for row in scan if row['T_C'] == recipe.T_C
                           and abs(row['equivalents'] - recipe.equivalents) < 1e-9 and row['cooling_margin_kW'] >= 0),
                          default=None)
    final_mass = float(res_nom['mass'][-1, 0])
    quench = E.quench_plan(vals, ok, final_mass, settings)
    iso = E.load_isolation(args.isolation)
    B_basis = dist['B_at_quench_mol_passing']['p05']
    plan = E.campaign_plan(recipe, B_basis, iso, float(res_nom['volume'][-1, 0]))
    calendar = E.campaign_calendar(plan)
    calendar_overlap = E.campaign_calendar(plan, overlap=True)
    worst_plan, worst_cal, worst_cal_overlap = E.worst_case_campaign(recipe, B_basis, iso,
                                                                     float(res_nom['volume'][-1, 0]))
    _, second_cal, second_cal_overlap = E.worst_case_campaign(recipe, B_basis, iso, float(res_nom['volume'][-1, 0]),
                                                              failed_batches=E.WORST_CASE['failed_batches'] + 1)
    compute_s = time.perf_counter() - t_start

    # Write the tables (not counted in the computation time)
    write_csv(out / 'item4b_condition_scan.csv', scan)
    write_csv(out / 'item4b_5_candidate_screen.csv', screen)
    write_csv(out / 'item4_nominal_profile.csv', S.profile_rows(res_nom, settings))
    write_csv(out / 'item4_profile_as_instructed.csv', S.profile_rows(res_rec, settings))
    write_csv(out / 'item4_key_times.csv', key_rows)
    write_csv(out / 'item5_confirmation_draws.csv',
              [dict(draw=i, passed=bool(ok[i]), IPC_reached_min=m['t_ipc'][i], impurity_limit_min=m['t_imp'][i],
                    cooling_margin_kW=m['cooling_margin_kW'][i], T_actual_C=m['T_set'][i],
                    equivalents_actual=m['equivalents'][i],
                    **{k: float(v[i]) for k, v in vals.items()}) for i in range(n_conf)])
    write_csv(out / 'item5_sensitivity_ranking.csv', sens_rows)
    write_csv(out / 'item6_tolerance_sweep.csv', tol)
    write_csv(out / 'item6_qc_delay.csv', qc_rows)
    write_csv(out / 'item6_feed_time_variation.csv', feed_rows)
    write_csv(out / 'item6_7_post_sample_action.csv', post_rows)
    write_csv(out / 'item6_water_tolerance.csv', water_rows)
    write_csv(out / 'item6_property_sensitivity.csv', prop_rows)
    write_csv(out / 'item8_failure_timing.csv', timing)
    write_csv(out / 'item8_detection_delay.csv', delay_rows)
    r = cases['brief_15C_jacket_until_failure']['res']
    write_csv(out / 'item8_failure_profile.csv',
              [dict(time_min=float(t), T_C=float(T), IPC_percent=float(a), C_to_B_percent=float(c))
               for t, T, a, c in zip(r['t'], r['T'][:, 0], M.ipc_percent(r)[:, 0], M.impurity_percent(r)[:, 0])
               if abs(t % 5) < 1e-9])
    write_csv(out / 'item8_failure_draws.csv',
              [dict(draw=i, **{k: float(fmc[k][i]) for k in ('T_at_failure', 'T_at_feed_end', 'reaction_peak',
                                                             'max_by_planned_end', 'hours_to_35C')})
               for i in range(n_conf)])
    write_csv(out / 'item2_vessel_check.csv', vessels)
    write_csv(out / 'item2_batch_steps.csv', plan['steps'])
    write_csv(out / 'item2_recovery_sensitivity.csv', plan['recovery_sensitivity'])
    write_csv(out / 'item2_campaign_calendar.csv', calendar['rows'])
    write_csv(out / 'item2_worst_case_calendar.csv',
              [dict(activity=a['activity'], serial_working_days=a['working_days'],
                    overlapped_working_days=b['working_days'], basis=a['basis'])
               for a, b in zip(worst_cal['rows'], worst_cal_overlap['rows'])])
    dump_json(out / 'verification.json', checks)

    results = dict(
        recipe=asdict(recipe), recipe_times=dict(qc_result_min=recipe.qc_result_min,
                                                 quench_complete_min=recipe.quench_complete_min),
        selection=dict(rule=S.SELECTION_RULE, chosen_screen_row=chosen_row, screen_draws=n_screen,
                       top_feasible=ranked[:10], confirmation_attempts=tried),
        acceptance=dict(pass_target=S.PASS_TARGET, design_sigma_conc=S.DESIGN_SIGMA_CONC,
                        design_sigma_T_C=S.DESIGN_SIGMA_T, kinetic_cv=S.KINETIC_CV,
                        ipc_basis='A + A-salt <= 1 % of initial A at the sample',
                        impurity_basis='C:B < 1.75 mol % when the quench is complete',
                        cooling_basis='15 C jacket can hold the set-point throughout'),
        item4b_min_T_capacity={fd: min((row['T_C'] for row in scan if row['feed_min'] == fd
                                         and abs(row['equivalents'] - recipe.equivalents) < 1e-9
                                         and row['cooling_margin_kW'] >= 0), default=None) for fd in S.SCAN_FEED},
        item4_window=window, item4_key_times=key_rows,
        item4b_effect_of_equivalents=[dict(equivalents=row['equivalents'], IPC_reached_min=row['IPC_reached_min'],
                                           impurity_limit_min=row['impurity_limit_min'], window_min=row['window_min'])
                                      for row in scan if row['T_C'] == recipe.T_C and row['feed_min'] == recipe.feed_min],
        item4b_effect_of_temperature=[dict(T_C=row['T_C'], IPC_reached_min=row['IPC_reached_min'],
                                           impurity_limit_min=row['impurity_limit_min'], window_min=row['window_min'],
                                           cooling_margin_kW=row['cooling_margin_kW'])
                                      for row in scan if abs(row['equivalents'] - recipe.equivalents) < 1e-9
                                      and row['feed_min'] == recipe.feed_min], item4_window_constant_Keq=window_const,
        item5_confirmation=conf, item5_distributions=dist, item5_kinetics_only=item5, item5_sensitivity=sens_rows,
        item5_constant_Keq_confirmation=conf_const,
        earliest_sample_meeting_target_min=bst_new['earliest'],
        sample_window_min=_sample_window(bst_new, recipe.sample_min),
        item6_limits=limits, item6_qc_delay=qc_rows, item6_qc_delay_max_h=qc_max_h, item6_feed_time=feed_rows,
        item7_post_sample_actions=post_rows, item7_recommended_post_sample=post_best,
        item6_water_tolerance=water_rows, item6_property_sensitivity=prop_rows,
        item8_detection_delay=delay_rows, campaign_calendar=calendar, quench=quench,
        campaign_calendar_overlapped=calendar_overlap,
        worst_case=dict(assumptions=dict(recovery=E.WORST_CASE['recovery'],
                                         failed_batches=E.WORST_CASE['failed_batches'],
                                         stage_minutes=E.WORST_CASE['stage_minutes']),
                        plan={k: v for k, v in worst_plan.items() if k not in ('steps', 'recovery_sensitivity')},
                        calendar_serial=worst_cal, calendar_overlapped=worst_cal_overlap,
                        extra_failure=dict(calendar_days_serial=second_cal['calendar_days'],
                                           calendar_days_overlapped=second_cal_overlap['calendar_days'])),
        item8_nominal=fail_nominal, item8_timing=timing, item8_monte_carlo=fail_mc,
        item2_vessels=vessels, item3_dynochem_min_feed=dyn, item3_python_min_feed_min=min_feed_python,
        item3_mixing=mixing, item3_prefeed_cooling_min=E.prefeed_cooling_min(recipe.T_C),
        isolation=iso, campaign=plan, verification=checks,
        runtime=dict(compute_seconds=round(compute_s, 1), steps=clock, workers=args.workers, quick=args.quick,
                     mode='main results' if args.main else 'full',
                     note='Computation only; writing tables, figures and reports is excluded (Tutorial 3).'),
        environment=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                         platform=platform.platform(), cpu_count=os.cpu_count()),
    )
    dump_json(out / 'summary.json', results)

    if not args.no_plots:
        t0 = time.perf_counter()
        import plots as P
        P.single_batch_curves(out, res_nom, cases, recipe, window)
        P.condition_scan_plot(out, scan, recipe)
        P.tolerance_sweep_plot(out, tol, S.PASS_TARGET)
        P.campaign_gantt(out, plan, calendar)
        P.uncertainty_bands(out, S.normal_metrics(recipe, S.make_batch(recipe, S.Draws(n_conf, 20261111)),
                                                  settings, keep=True)['res'], recipe, ok)
        # Same draws under design and stressed variation, to show why the sample time sits where it does
        d_conf = S.Draws(n_conf, 20261111)
        m_stress = S.normal_metrics(recipe, S.make_batch(recipe, d_conf, S.STRESS_SIGMA_CONC, S.STRESS_SIGMA_T),
                                    settings)
        bst_stress = S.best_sample_time(m_stress, recipe)
        P.pass_vs_sample_time(out, [('design variation (1 %, 1 C)', bst_new['times'], bst_new['curve']),
                                    ('stressed variation (2 %, 2 C)', bst_stress['times'], bst_stress['curve'])],
                              S.PASS_TARGET, recipe.sample_min)
        P.qc_delay_plot(out, post_rows, S.PASS_TARGET, post_best['post_sample_T_C'])
        P.sensitivity_ranking(out, sens_rows)
        P.cooling_failure_plot(out, cases, fmc, timing, recipe)
        lap('figures (not part of the computation time)', t0)

    report.write_all(out, results)
    print(f"\nComputation time {compute_s:.1f} s (results only; tables and figures excluded). Results in {out}")
    print(f"Selected recipe: {recipe.T_C:g} C, {recipe.equivalents:g} eq NaOEt, {recipe.feed_min:g} min feed, "
          f"sample at {recipe.sample_min:g} min -> {conf['passes']}/{conf['draws']} draws pass")
    return 0


if __name__ == '__main__':
    sys.exit(main())
