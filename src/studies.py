"""Simulation studies for brief items 4 to 8.

A simulated batch in normal operation is accepted when all of the following hold:
  - IPC at the sample time: A + A_salt <= 1.0 % of the A charged.
  - Impurity at the end of reaction: C : B < 1.75 mol %. The end of reaction is taken as the
    completion of the quench (sample + QC turnaround + quench), because the batch is held in
    the reactor until the QC result is available.
  - Temperature <= 35 degC. Normal operation is temperature controlled, so this applies to
    the set-point.
  - The jacket, with coolant at 15 degC, can remove the heat needed to hold the set-point
    throughout the batch.

A recipe is accepted when at least PASS_TARGET of the Monte Carlo draws pass.
"""
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor
import math

import numpy as np
from scipy.stats import spearmanr

import model as M

PASS_TARGET = 0.99            # fraction of Monte Carlo draws that must pass
KINETIC_CV = 0.15             # 15 % standard error on every parameter (brief item 5)
DESIGN_SIGMA_CONC = 0.01      # relative SD of the NaOEt solution concentration (design basis)
DESIGN_SIGMA_T = 1.0          # SD of the achieved reaction temperature, degC (design basis)
STRESS_SIGMA_CONC = 0.02      # wider variation, used only to rank candidate recipes
STRESS_SIGMA_T = 2.0
SAMPLE_STEP_MIN = 10.0        # sample times are given to the nearest 10 min
HORIZON_MIN = 3000.0          # long enough for the impurity limit to be reached
QC_DELAYS_H = (0, 0.5, 1, 2, 3, 4, 6, 8)     # late QC results tested (hours beyond the planned quench)
POST_SAMPLE_OPTIONS = ((None, 0.0), (20.0, 30.0), (19.0, 90.0), (18.0, 120.0))   # (hold degC, ramp min)


# ---------------------------------------------------------------------------
# Random draws
#
# The same draws are reused across cases (paired sampling), so differences between cases
# are not caused by sampling noise.
# ---------------------------------------------------------------------------
class Draws:
    """Standard normal deviates for N draws.

    Columns 0-9 perturb the kinetic and thermal parameters, column 10 the NaOEt concentration
    and column 11 the reaction temperature. The remaining columns are spare.
    """
    def __init__(self, n, seed):
        self.n, self.seed = n, seed
        self.z = np.random.default_rng(seed).standard_normal((n, 16))

    def params(self, kinetic_cv=KINETIC_CV):
        return M.BASE * M.lognormal_factors(self.z[:, :10], kinetic_cv) if kinetic_cv > 0 \
            else np.tile(M.BASE, (self.n, 1))

    def conc_factor(self, sigma):
        """Ratio of actual to intended NaOEt concentration.

        The feed volume is fixed, so the moles of NaOEt fed change in proportion.
        """
        return 1 + sigma * self.z[:, 10]

    def T_offset(self, sigma):
        """Offset between the achieved and intended reaction temperature (constant over the batch)."""
        return sigma * self.z[:, 11]


def make_batch(recipe, draws=None, sigma_conc=DESIGN_SIGMA_CONC, sigma_T=DESIGN_SIGMA_T,
               kinetic_cv=KINETIC_CV, feed_stop_min=None):
    """Build a Batch for a recipe, either a single nominal run or one run per draw."""
    if draws is None:                                       # single run with nominal values
        p, cf, dT = M.BASE[None, :], np.ones(1), np.zeros(1)
    else:
        p, cf, dT = draws.params(kinetic_cv), draws.conc_factor(sigma_conc), draws.T_offset(sigma_T)
    T = recipe.T_C + dT
    return M.Batch(params=p, equivalents=recipe.equivalents * cf, T_set=T, T0=T,
                   feed_min=recipe.feed_min, feed_T_C=recipe.feed_T_C, feed_stop_min=feed_stop_min)


# ---------------------------------------------------------------------------
# Normal operation
# ---------------------------------------------------------------------------
def normal_metrics(recipe, batch, settings=M.Settings(), t_end=HORIZON_MIN, keep=False):
    """Time to pass the IPC, time to reach the impurity limit and minimum cooling margin, per draw."""
    res = M.simulate(batch, t_end, settings, extra_times=(recipe.sample_min, recipe.qc_result_min,
                                                          recipe.quench_complete_min))
    ipc = M.ipc_percent(res)
    imp = M.impurity_percent(res)
    req, avail = M.cooling_duty(res, settings)
    out = dict(
        t_ipc=M.first_crossing(res['t'], ipc, M.IPC_LIMIT_PERCENT, after=recipe.feed_min),
        t_imp=M.first_crossing(res['t'], imp, M.IMPURITY_LIMIT_PERCENT, after=recipe.feed_min,
                               direction='up'),
        cooling_margin_kW=(avail - req).min(axis=0),
        max_required_kW=req.max(axis=0),
        T_set=batch.T_set, equivalents=batch.equivalents,
    )
    if keep:
        out['res'] = res
    return out


def at_times(res, recipe):
    """IPC result, C : B and amounts at the sample, QC result and quench times."""
    ipc, imp = M.ipc_percent(res), M.impurity_percent(res)
    return dict(
        ipc_at_sample=M.interp_at(res, ipc, recipe.sample_min),
        free_A_at_sample=M.interp_at(res, 100 * res['A'] / M.N_A0, recipe.sample_min),
        CB_at_QC=M.interp_at(res, imp, recipe.qc_result_min),
        CB_at_quench=M.interp_at(res, imp, recipe.quench_complete_min),
        B_at_quench=M.interp_at(res, res['species']['B'], recipe.quench_complete_min),
        NaOEt_at_quench=M.interp_at(res, res['species']['NaOEt'], recipe.quench_complete_min),
        A_salt_at_quench=M.interp_at(res, res['S'], recipe.quench_complete_min),
        C_at_quench=M.interp_at(res, res['C'], recipe.quench_complete_min),
    )


def pass_mask(m, sample_min, recipe, extra_delay_min=0.0):
    """Boolean array, True for draws that meet every acceptance criterion at this sample time."""
    end = sample_min + recipe.qc_turnaround_min + recipe.quench_min + extra_delay_min
    return ((m['t_ipc'] <= sample_min) & (m['t_imp'] > end) & (m['cooling_margin_kW'] >= 0)
            & (m['T_set'] <= M.T_LIMIT_C))


def failure_reasons(m, sample_min, recipe):
    end = sample_min + recipe.qc_turnaround_min + recipe.quench_min
    return dict(IPC_not_reached=int((m['t_ipc'] > sample_min).sum()),
                impurity_over_limit=int((m['t_imp'] <= end).sum()),
                cooling_capacity_short=int((m['cooling_margin_kW'] < 0).sum()))


def pass_curve(m, recipe, times):
    return np.array([pass_mask(m, ts, recipe).mean() for ts in times])


def best_sample_time(m, recipe, target=PASS_TARGET):
    """Find the earliest sample time that meets the pass target, and the sample time with the
    highest pass fraction (the earlier one if several are equal). Times are in 10 min steps."""
    times = np.arange(math.ceil(recipe.feed_min / SAMPLE_STEP_MIN) * SAMPLE_STEP_MIN,
                      HORIZON_MIN - 300, SAMPLE_STEP_MIN)
    curve = pass_curve(m, recipe, times)
    ok = np.flatnonzero(curve >= target)
    earliest = float(times[ok[0]]) if len(ok) else None
    i_best = int(np.argmax(curve))
    return dict(earliest=earliest, earliest_fraction=float(curve[ok[0]]) if len(ok) else None,
                best=float(times[i_best]), best_fraction=float(curve[i_best]),
                times=times, curve=curve)


def wilson(k, n, z=1.959963984540054):
    """95 % Wilson score interval for k passes out of n [R24]."""
    if n == 0:
        return (0.0, 1.0)
    f = k / n
    d = 1 + z * z / n
    c = (f + z * z / (2 * n)) / d
    h = z * math.sqrt(f * (1 - f) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


# ---------------------------------------------------------------------------
# Item 4: nominal profiles, quality window and condition scan
# ---------------------------------------------------------------------------
def nominal_run(recipe, settings=M.Settings(), t_end=HORIZON_MIN):
    """Single run with nominal parameters, returning the profiles and the key quality times."""
    batch = make_batch(recipe)
    m = normal_metrics(recipe, batch, settings, t_end, keep=True)
    res = m['res']
    vals = {k: float(v[0]) for k, v in at_times(res, recipe).items()}
    window = dict(
        IPC_reached_min=float(m['t_ipc'][0]),
        impurity_limit_reached_min=float(m['t_imp'][0]),
        window_min=float(m['t_imp'][0] - m['t_ipc'][0]),
        cooling_margin_min_kW=float(m['cooling_margin_kW'][0]),
        max_required_cooling_kW=float(m['max_required_kW'][0]),
        **vals)
    return res, window


def profile_rows(res, settings=M.Settings(), member=0, step=5.0):
    """Rows for the profile CSV: all species (mol and mol/L), IPC, C : B, temperature and volume."""
    t = res['t']
    keep = np.flatnonzero(np.isclose(np.mod(t, step), 0) | np.isclose(np.mod(t, step), step))
    ipc, imp = M.ipc_percent(res), M.impurity_percent(res)
    rows = []
    for i in keep:
        V = res['volume'][i, member]
        row = dict(time_min=float(t[i]), T_C=float(res['T'][i, member]), volume_L=float(V),
                   mass_kg=float(res['mass'][i, member]))
        for s in M.SPECIES:
            n = float(res['species'][s][i, member])
            row[f'{s}_mol'] = n
            row[f'{s}_mol_L'] = n / V
        row['IPC_A_plus_salt_percent'] = float(ipc[i, member])
        row['free_A_percent'] = float(100 * res['A'][i, member] / M.N_A0)
        row['C_to_B_mol_percent'] = float(imp[i, member])
        rows.append(row)
    return rows


SCAN_T = np.arange(14.0, 26.01, 1.0)
SCAN_EQ = np.round(np.arange(1.00, 1.2001, 0.025), 3)
SCAN_FEED = (120.0, 180.0, 240.0, 300.0, 360.0)


def _scan_one_feed(args):
    """Nominal scan over temperature and NaOEt equivalents for one feed time."""
    feed, settings = args
    TT, EE = np.meshgrid(SCAN_T, SCAN_EQ, indexing='ij')
    TT, EE = TT.ravel(), EE.ravel()
    n = len(TT)
    batch = M.Batch(params=np.tile(M.BASE, (n, 1)), equivalents=EE, T_set=TT, T0=TT, feed_min=feed)
    r = M.Recipe(feed_min=feed)
    m = normal_metrics(r, batch, settings)
    fail = cooling_failure_metrics(batch, settings, feed / 2)
    rows = []
    for j in range(n):
        t_ipc, t_imp = m['t_ipc'][j], m['t_imp'][j]
        sample = max(feed, math.ceil(t_ipc / SAMPLE_STEP_MIN) * SAMPLE_STEP_MIN) if np.isfinite(t_ipc) else math.inf
        usable = t_imp - r.qc_turnaround_min - r.quench_min - sample
        rows.append(dict(feed_min=feed, T_C=float(TT[j]), equivalents=float(EE[j]),
                         IPC_reached_min=float(t_ipc), impurity_limit_min=float(t_imp),
                         window_min=float(t_imp - t_ipc),
                         earliest_sample_min=float(sample),
                         spare_time_after_quench_min=float(usable),
                         cooling_margin_kW=float(m['cooling_margin_kW'][j]),
                         nominal_pass=bool(np.isfinite(sample) and usable > 0 and m['cooling_margin_kW'][j] >= 0),
                         failure_T_at_feed_end_C=float(fail['T_at_feed_end'][j]),
                         failure_reaction_peak_C=float(fail['reaction_peak'][j]),
                         failure_hours_to_35C=float(fail['hours_to_35C'][j])))
    return rows


def condition_scan(settings=M.Settings(), workers=1):
    """Item 4b: nominal runs over temperature, NaOEt equivalents and feed time."""
    tasks = [(f, settings) for f in SCAN_FEED]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            parts = list(pool.map(_scan_one_feed, tasks))
    else:
        parts = list(map(_scan_one_feed, tasks))
    return [row for part in parts for row in part]


# ---------------------------------------------------------------------------
# Items 4b to 6: candidate screen under uncertainty and confirmation of the selected recipe
# ---------------------------------------------------------------------------
CAND_T = (18.0, 20.0, 21.0, 22.0, 23.0, 24.0)
CAND_EQ = (1.025, 1.05, 1.075, 1.10)
CAND_FEED = (180.0, 240.0, 300.0)

TIE_BAND = 0.0      # only exact ties are broken by the secondary criteria

SELECTION_RULE = ('(1) at least 99 % of the screen draws pass at the chosen sample time with design-basis '
                  'variation; (2) the nominal reaction-driven peak after an undetected cooling failure is '
                  'at most 35 C; (3) the highest pass fraction under stressed variation (2 % concentration '
                  'SD, 2 C temperature SD), which measures robustness; (4) exact ties are broken by the larger '
                  'cooling margin (1st percentile), then by the earlier sample time. The selected recipe is '
                  'then checked with fresh draws and against property, utility, water and Keq-convention '
                  'sensitivities.')


def _screen_one(args):
    """Monte Carlo screen of one candidate recipe at design and stressed variation."""
    T, eq, feed, n, seed, settings = args
    r = M.Recipe(T_C=T, equivalents=eq, feed_min=feed)
    d = Draws(n, seed)
    m_design = normal_metrics(r, make_batch(r, d), settings, t_end=1500)
    m_stress = normal_metrics(r, make_batch(r, d, STRESS_SIGMA_CONC, STRESS_SIGMA_T), settings, t_end=1500)
    bd = best_sample_time(m_design, r)
    bs = best_sample_time(m_stress, r)
    # Robustness is measured at the sample time that performs best under stressed variation.
    # The candidate is only feasible if the design-basis pass fraction at that time meets the target.
    ts = bs['best']
    design_at_ts = float(pass_mask(m_design, ts, r).mean())
    return dict(T_C=T, equivalents=eq, feed_min=feed, draws=n,
                earliest_sample_design_min=bd['earliest'],
                best_sample_design_min=bd['best'], best_pass_design=bd['best_fraction'],
                robust_sample_min=ts, stressed_pass_at_robust_sample=bs['best_fraction'],
                design_pass_at_robust_sample=design_at_ts,
                feasible=bool(bd['earliest'] is not None and design_at_ts >= PASS_TARGET),
                cooling_shortfall_draws_design=int((m_design['cooling_margin_kW'] < 0).sum()),
                cooling_margin_p01_kW=float(np.percentile(m_design['cooling_margin_kW'], 1)))


def candidate_screen(settings=M.Settings(), n=300, seed=20261110, workers=1):
    """Screen every combination of CAND_T, CAND_EQ and CAND_FEED."""
    tasks = [(T, e, f, n, seed, settings) for f in CAND_FEED for T in CAND_T for e in CAND_EQ]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            return list(pool.map(_screen_one, tasks))
    return list(map(_screen_one, tasks))


def select_recipe(screen_rows, scan_rows):
    """Select the operating recipe from the screen results using SELECTION_RULE."""
    peak = {(r['T_C'], r['equivalents'], r['feed_min']): r['failure_reaction_peak_C'] for r in scan_rows}
    ok = [r for r in screen_rows if r['feasible']
          and peak.get((r['T_C'], r['equivalents'], r['feed_min']), 99) <= M.T_LIMIT_C]
    if not ok:
        raise RuntimeError('No candidate meets the acceptance target')
    top = max(r['stressed_pass_at_robust_sample'] for r in ok)
    near = [r for r in ok if r['stressed_pass_at_robust_sample'] >= top - TIE_BAND]
    near.sort(key=lambda r: (-r['cooling_margin_p01_kW'], r['robust_sample_min']))
    chosen = near[0]
    return M.Recipe(T_C=chosen['T_C'], equivalents=chosen['equivalents'], feed_min=chosen['feed_min'],
                    sample_min=chosen['robust_sample_min']), chosen


def confirm(recipe, settings=M.Settings(), n=1000, seed=20261111):
    """Check the selected recipe with a new, independent set of draws (design-basis variation)."""
    d = Draws(n, seed)
    m = normal_metrics(recipe, make_batch(recipe, d), settings, keep=True)
    vals = at_times(m.pop('res'), recipe)
    ok = pass_mask(m, recipe.sample_min, recipe)
    k = int(ok.sum())
    lo, hi = wilson(k, n)
    return m, vals, ok, dict(draws=n, seed=seed, passes=k, pass_fraction=k / n, wilson95_low=lo,
                             wilson95_high=hi, meets_target=k / n >= PASS_TARGET,
                             **failure_reasons(m, recipe.sample_min, recipe))


def distribution_summary(vals, m, ok, recipe):
    """Percentiles of the main quality results across the draws."""
    q = lambda x, p: float(np.percentile(x[np.isfinite(x)], p))
    B_ok = vals['B_at_quench'][ok]
    return dict(
        IPC_at_sample_percent=dict(p50=q(vals['ipc_at_sample'], 50), p95=q(vals['ipc_at_sample'], 95),
                                   p99=q(vals['ipc_at_sample'], 99), max=float(vals['ipc_at_sample'].max())),
        CB_at_quench_percent=dict(p50=q(vals['CB_at_quench'], 50), p95=q(vals['CB_at_quench'], 95),
                                  p99=q(vals['CB_at_quench'], 99), max=float(vals['CB_at_quench'].max())),
        IPC_reached_min=dict(p1=q(m['t_ipc'], 1), p50=q(m['t_ipc'], 50), p99=q(m['t_ipc'], 99)),
        impurity_limit_min=dict(p1=q(m['t_imp'], 1), p50=q(m['t_imp'], 50)),
        window_min=dict(p1=q(m['t_imp'] - m['t_ipc'], 1), p50=q(m['t_imp'] - m['t_ipc'], 50)),
        B_at_quench_mol_passing=dict(p05=float(np.percentile(B_ok, 5)) if len(B_ok) else None,
                                     p50=float(np.percentile(B_ok, 50)) if len(B_ok) else None),
        cooling_margin_kW=dict(min=float(m['cooling_margin_kW'].min()),
                               p01=q(m['cooling_margin_kW'], 1)),
    )


def sensitivity_ranking(recipe, settings=M.Settings(), n=1000, seed=20261111):
    """Item 5: parameter uncertainty alone, with the operating conditions at their nominal values.

    The influence of each parameter is measured by its Spearman rank correlation with the time
    to pass the IPC, the time to reach the impurity limit, C : B at the quench and the minimum
    cooling margin.
    """
    d = Draws(n, seed)
    m = normal_metrics(recipe, make_batch(recipe, d, 0.0, 0.0), settings, keep=True)
    vals = at_times(m.pop('res'), recipe)
    ok = pass_mask(m, recipe.sample_min, recipe)
    P = d.params()
    rows = []
    for j, name in enumerate(M.PARAMETER_NAMES):
        rows.append(dict(parameter=name,
                         rho_IPC_time=float(spearmanr(P[:, j], m['t_ipc']).statistic),
                         rho_impurity_limit_time=float(spearmanr(P[:, j], np.minimum(m['t_imp'], 1e6)).statistic),
                         rho_CB_at_quench=float(spearmanr(P[:, j], vals['CB_at_quench']).statistic),
                         rho_cooling_margin=float(spearmanr(P[:, j], m['cooling_margin_kW']).statistic)))
    k = int(ok.sum())
    lo, hi = wilson(k, n)
    return rows, m, vals, dict(draws=n, passes=k, pass_fraction=k / n, wilson95_low=lo, wilson95_high=hi,
                               **failure_reasons(m, recipe.sample_min, recipe))


# ---------------------------------------------------------------------------
# Item 6: common-cause variation, late QC results and feed-time variation
# ---------------------------------------------------------------------------
TOL_CONC = (0.0, 0.005, 0.01, 0.015, 0.02, 0.03)
TOL_T = (0.0, 0.5, 1.0, 1.5, 2.0, 3.0)


def _tol_one(args):
    """Pass fraction for one combination of concentration SD and temperature SD."""
    recipe, sc, sT, kin, n, seed, settings = args
    d = Draws(n, seed)
    end = recipe.quench_complete_min + 60
    m = normal_metrics(recipe, make_batch(recipe, d, sc, sT, kin), settings, t_end=end)
    ok = pass_mask(m, recipe.sample_min, recipe)
    k = int(ok.sum())
    return dict(concentration_SD=sc, temperature_SD_C=sT, kinetic_CV=kin, draws=n, passes=k,
                pass_fraction=k / n, wilson95_low=wilson(k, n)[0], meets_target=k / n >= PASS_TARGET,
                **failure_reasons(m, recipe.sample_min, recipe))


def tolerance_sweep(recipe, settings=M.Settings(), n=1000, seed=20261112, workers=1):
    """Pass fraction over a grid of concentration and temperature SDs, with and without
    parameter uncertainty."""
    tasks = [(recipe, sc, sT, kin, n, seed, settings)
             for kin in (0.0, KINETIC_CV) for sT in TOL_T for sc in TOL_CONC]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            return list(pool.map(_tol_one, tasks))
    return list(map(_tol_one, tasks))


def tolerable_limits(rows):
    """Largest SD of each factor that still meets the pass target, with the other factor at its
    design value and parameter uncertainty included."""
    k = [r for r in rows if r['kinetic_CV'] > 0]
    conc = [r['concentration_SD'] for r in k if r['temperature_SD_C'] == DESIGN_SIGMA_T and r['meets_target']]
    temp = [r['temperature_SD_C'] for r in k if r['concentration_SD'] == DESIGN_SIGMA_CONC and r['meets_target']]
    return dict(max_concentration_SD_at_design_T_SD=max(conc) if conc else None,
                max_temperature_SD_at_design_conc_SD=max(temp) if temp else None,
                design_concentration_SD=DESIGN_SIGMA_CONC, design_temperature_SD_C=DESIGN_SIGMA_T)


def qc_delay_study(m, recipe, delays_h=QC_DELAYS_H):
    """Pass fraction when the QC result is late and the batch is held at the reaction temperature."""
    rows = []
    for h in delays_h:
        ok = pass_mask(m, recipe.sample_min, recipe, extra_delay_min=60 * h)
        rows.append(dict(extra_delay_h=h, pass_fraction=float(ok.mean()), passes=int(ok.sum())))
    ok_h = [r['extra_delay_h'] for r in rows if r['pass_fraction'] >= PASS_TARGET]
    return rows, (max(ok_h) if ok_h else None)


def feed_time_variation(recipe, settings=M.Settings(), n=1000, seed=20261111, rel=(-0.1, 0.1)):
    """Pass fraction when the feed is delivered 10 % faster or slower, sampling at the same time."""
    rows = []
    for x in rel:
        r = replace(recipe, feed_min=recipe.feed_min * (1 + x))
        if r.feed_min > recipe.sample_min:
            continue
        d = Draws(n, seed)
        m = normal_metrics(r, make_batch(r, d), settings, t_end=recipe.quench_complete_min + 60)
        ok = pass_mask(m, recipe.sample_min, r)
        rows.append(dict(feed_min=r.feed_min, change_percent=100 * x, pass_fraction=float(ok.mean()),
                         **failure_reasons(m, recipe.sample_min, r)))
    return rows


# ---------------------------------------------------------------------------
# Item 8: undetected cooling failure
# ---------------------------------------------------------------------------
def cooling_failure_metrics(batch, settings, failure_min, t_end=1440.0, controlled=False,
                            planned_end_min=None, keep=False):
    """Temperature response to a loss of cooling at failure_min (brief item 8).

    The jacket inlet is at 15 degC until the failure and there is no cooling afterwards. The feed
    and the agitator continue. Results per draw:
      T_at_failure, T_at_feed_end
      reaction_peak     highest temperature reached before the reaction heat falls below the
                        agitator power after the end of the feed. Beyond this point the rise
                        is due to agitation alone.
      T_at_planned_end  temperature at the planned quench time, if given
      hours_to_35C      time from the failure until 35 degC is reached
    """
    res = M.simulate(batch, t_end, settings, mode='energy', failure_min=failure_min,
                     controlled_until_failure=controlled)
    t, T = res['t'], res['T']
    q = M.heat_release_kW(res, settings)
    stir_kW = settings.agitator_W / 1000
    after = t >= batch.feed_end
    below = (q < stir_kW) & after[:, None]
    i_end = np.where(below.any(axis=0), below.argmax(axis=0), len(t) - 1)
    i_fail = int(np.searchsorted(t, failure_min))
    reaction_peak = np.array([T[i_fail:max(i, i_fail) + 1, j].max() for j, i in enumerate(i_end)])
    t35 = M.first_crossing(t, T, M.T_LIMIT_C, after=0.0, direction='up')
    out = dict(T_at_failure=M.interp_at(res, T, failure_min),
               T_at_feed_end=M.interp_at(res, T, batch.feed_end),
               reaction_peak=reaction_peak, reaction_peak_time=t[i_end],
               max_24h=T.max(axis=0), hours_to_35C=(t35 - failure_min) / 60)
    if planned_end_min is not None:
        out['T_at_planned_end'] = M.interp_at(res, T, planned_end_min)
        out['max_by_planned_end'] = np.array([T[t <= planned_end_min, j].max() for j in range(T.shape[1])])
    if keep:
        out['res'] = res
    return out


def failure_study(recipe, settings=M.Settings(), n=1000, seed=20261111):
    """Item 8 scenario (nominal and Monte Carlo), with comparison cases and failure timing."""
    tf = recipe.feed_min / 2
    end = recipe.quench_complete_min
    cases = {}
    nb = make_batch(recipe)
    cases['brief_15C_jacket_until_failure'] = cooling_failure_metrics(nb, settings, tf, planned_end_min=end, keep=True)
    cases['controlled_at_setpoint_until_failure'] = cooling_failure_metrics(nb, settings, tf, controlled=True,
                                                                            planned_end_min=end, keep=True)
    cases['no_agitator_heat'] = cooling_failure_metrics(nb, replace(settings, agitator_W=0.0), tf,
                                                        planned_end_min=end, keep=True)
    # Failure detected after 15 min and the feed stopped, as in the operator instructions
    sb = make_batch(recipe, feed_stop_min=tf + 15)
    cases['feed_stopped_15min_after_failure'] = cooling_failure_metrics(sb, settings, tf, planned_end_min=end, keep=True)
    timing = []
    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        f = cooling_failure_metrics(nb, settings, max(frac * recipe.feed_min, 1e-3), planned_end_min=end)
        timing.append(dict(failure_fraction_of_feed=frac, failure_min=frac * recipe.feed_min,
                           T_at_failure_C=float(f['T_at_failure'][0]),
                           reaction_peak_C=float(f['reaction_peak'][0]),
                           max_by_planned_end_C=float(f['max_by_planned_end'][0]),
                           hours_to_35C=float(f['hours_to_35C'][0])))
    d = Draws(n, seed)
    mc = cooling_failure_metrics(make_batch(recipe, d), settings, tf, planned_end_min=end, keep=True)
    return cases, timing, mc


def summarise_failure(f, idx=0):
    """Results of a single cooling-failure run as plain floats."""
    keys = ('T_at_failure', 'T_at_feed_end', 'reaction_peak', 'reaction_peak_time',
            'max_by_planned_end', 'T_at_planned_end', 'hours_to_35C', 'max_24h')
    return {k: float(f[k][idx]) for k in keys if k in f}


def summarise_failure_mc(f):
    """Percentiles of the cooling-failure results across the draws."""
    out = {}
    for k in ('T_at_failure', 'T_at_feed_end', 'reaction_peak', 'max_by_planned_end', 'hours_to_35C'):
        x = f[k][np.isfinite(f[k])]
        out[k] = dict(p50=float(np.percentile(x, 50)), p95=float(np.percentile(x, 95)),
                      p99=float(np.percentile(x, 99)), max=float(x.max()), min=float(x.min()))
    n = len(f['reaction_peak'])
    out['draws'] = n
    out['reaction_peak_over_35C'] = int((f['reaction_peak'] > M.T_LIMIT_C).sum())
    out['over_35C_by_planned_end'] = int((f['max_by_planned_end'] > M.T_LIMIT_C).sum())
    return out


# ---------------------------------------------------------------------------
# Item 7: action after sampling (cooling the batch while the QC result is awaited)
# ---------------------------------------------------------------------------
def post_sample_profile(batch, recipe, T_hold, ramp_min=60.0):
    """Temperature profile that holds the set-point until sampling and then ramps linearly to
    T_hold. Each draw keeps its own temperature offset."""
    drop = T_hold - recipe.T_C
    if ramp_min <= 0:   # no ramp: step change at the sample time (zero drop = hold at set-point)
        return lambda t: batch.T_set + (drop if t >= recipe.sample_min else 0.0)
    return lambda t: batch.T_set + drop * min(max((t - recipe.sample_min) / ramp_min, 0.0), 1.0)


def post_sample_action_study(recipe, settings=M.Settings(), n=1000, seed=20261111,
                             options=POST_SAMPLE_OPTIONS, delays_h=QC_DELAYS_H):
    """Compare post-sample hold temperatures.

    For each (hold temperature, ramp time) option the study reports the pass fraction, including
    the cooling capacity during the ramp, and the longest QC delay that still meets the target.
    """
    d = Draws(n, seed)
    rows = []
    for T_hold, ramp_min in options:
        batch = make_batch(recipe, d)
        fn = None if T_hold is None else post_sample_profile(batch, recipe, T_hold, ramp_min)
        res = M.simulate(batch, recipe.quench_complete_min + 60 * max(delays_h) + 60, settings,
                         temperature_fn=fn, extra_times=(recipe.sample_min, recipe.quench_complete_min))
        ipc, imp = M.ipc_percent(res), M.impurity_percent(res)
        req, avail = M.cooling_duty(res, settings)
        m = dict(t_ipc=M.first_crossing(res['t'], ipc, M.IPC_LIMIT_PERCENT, after=recipe.feed_min),
                 t_imp=M.first_crossing(res['t'], imp, M.IMPURITY_LIMIT_PERCENT, after=recipe.feed_min, direction='up'),
                 cooling_margin_kW=(avail - req).min(axis=0), T_set=batch.T_set)
        fractions = {h: float(pass_mask(m, recipe.sample_min, recipe, 60 * h).mean()) for h in delays_h}
        ok_h = [h for h in delays_h if fractions[h] >= PASS_TARGET]
        rows.append(dict(post_sample_T_C=recipe.T_C if T_hold is None else T_hold,
                         action='hold at set-point' if T_hold is None else f'lower set-point to {T_hold:g} C over {ramp_min:g} min',
                         ramp_min=ramp_min,
                         pass_fraction_on_time=fractions[0],
                         cooling_capacity_short=int((m['cooling_margin_kW'] < 0).sum()),
                         CB_at_quench_p99=float(np.percentile(M.interp_at(res, imp, recipe.quench_complete_min), 99)),
                         max_QC_delay_h_at_target=max(ok_h) if ok_h else None,
                         **{f'pass_if_QC_late_{h:g}h': fractions[h] for h in delays_h}))
    return rows


def recommend_post_sample(rows):
    """Option that tolerates the longest QC delay without any cooling shortfall. Where options
    are equal, the warmer hold temperature is preferred."""
    ok = [r for r in rows if r['cooling_capacity_short'] == 0 and r['pass_fraction_on_time'] >= PASS_TARGET
          and r['max_QC_delay_h_at_target'] is not None]
    return max(ok, key=lambda r: (r['max_QC_delay_h_at_target'], r['post_sample_T_C']))


# ---------------------------------------------------------------------------
# Physical property and utility sensitivity
# ---------------------------------------------------------------------------
# Literature mixture Cp: NMP 166.2 J/(mol K) = 1.677 kJ/(kg K) [R4], ethanol 112.3 J/(mol K) =
# 2.438 kJ/(kg K) [R3], weighted by the solvent masses.
CP_LITERATURE = (307.84 * 1.677 + 157.18 * 2.438) / 465.02

PROPERTY_CASES = (
    ('base case', {}),
    ('UA -20 %', dict(ua_scale=0.8)),
    ('UA +20 %', dict(ua_scale=1.2)),
    ('coolant inlet 16 C', dict(coolant_C=16.0)),
    ('coolant inlet 14 C', dict(coolant_C=14.0)),
    ('Cp -10 %', dict(cp_kJ_kg_K=M.CP_KJ_KG_K * 0.9)),
    ('Cp +10 %', dict(cp_kJ_kg_K=M.CP_KJ_KG_K * 1.1)),
    ('Cp from literature solvent data', dict(cp_kJ_kg_K=CP_LITERATURE)),
    ('density -5 %', dict(rho_kg_L=M.RHO_KG_L * 0.95)),
    ('density +5 %', dict(rho_kg_L=M.RHO_KG_L * 1.05)),
    ('agitator power +50 %', dict(agitator_W=M.AGITATOR_W * 1.5)),
)


def property_sensitivity(recipe, settings=M.Settings(), n=1000, seed=20261111, cases=PROPERTY_CASES):
    """Effect of each uncertain physical property or utility on the pass fraction (Monte Carlo)
    and on the nominal cooling-failure temperatures. One factor is changed at a time."""
    d = Draws(n, seed)
    rows = []
    for label, change in cases:
        s = replace(settings, **change)
        m = normal_metrics(recipe, make_batch(recipe, d), s, t_end=recipe.quench_complete_min + 60)
        ok = pass_mask(m, recipe.sample_min, recipe)
        f = cooling_failure_metrics(make_batch(recipe), s, recipe.feed_min / 2,
                                    planned_end_min=recipe.quench_complete_min)
        rows.append(dict(case=label, pass_fraction=float(ok.mean()),
                         min_cooling_margin_kW=float(m['cooling_margin_kW'].min()),
                         failure_reaction_peak_C=float(f['reaction_peak'][0]),
                         failure_max_by_planned_end_C=float(f['max_by_planned_end'][0]),
                         **failure_reasons(m, recipe.sample_min, recipe)))
    return rows


# ---------------------------------------------------------------------------
# Water in the solvents
# ---------------------------------------------------------------------------
SOLVENT_MASS_KG = 500 * (M.NMP_KG_PER_L_SOLVENT + M.ETOH_KG_PER_L_SOLVENT)   # 465 kg, reactor + feed
MW_WATER = 18.015


def water_tolerance(recipe, settings=M.Settings(), n=1000, seed=20261111,
                    water_mol=(0.0, 1.0, 1.5, 2.0, 3.0, 5.0)):
    """Pass fraction when water in the solvents destroys part of the NaOEt charge.

    Water reacts with sodium ethoxide (NaOEt + H2O -> NaOH + EtOH), so each mole of water is
    treated as the loss of one mole of NaOEt. Hydroxide is assumed not to take part in the
    reactions, which is a simplification.
    """
    d = Draws(n, seed)
    rows = []
    for w in water_mol:
        r = replace(recipe, equivalents=recipe.equivalents - w / M.N_A0)
        m = normal_metrics(r, make_batch(r, d), settings, t_end=recipe.quench_complete_min + 60)
        ok = pass_mask(m, recipe.sample_min, r)
        rows.append(dict(water_mol=w, water_ppm_in_solvent=1e6 * w * MW_WATER / 1000 / SOLVENT_MASS_KG,
                         effective_equivalents=r.equivalents, pass_fraction=float(ok.mean()),
                         meets_target=float(ok.mean()) >= PASS_TARGET,
                         **failure_reasons(m, recipe.sample_min, r)))
    return rows


# ---------------------------------------------------------------------------
# Item 8: response to a detected cooling failure
# ---------------------------------------------------------------------------
def detection_delay_study(recipe, settings=M.Settings(), delays=(5.0, 15.0, 30.0, 60.0, None),
                          n=1000, seed=20261111):
    """Temperature when the cooling failure is detected after a delay and the feed is stopped.

    A delay of None means the failure is never detected and the feed runs to completion.
    """
    tf = recipe.feed_min / 2
    d = Draws(n, seed)
    rows = []
    for delay in delays:
        stop = None if delay is None else tf + delay
        nominal = cooling_failure_metrics(make_batch(recipe, feed_stop_min=stop), settings, tf,
                                          planned_end_min=recipe.quench_complete_min)
        mc = cooling_failure_metrics(make_batch(recipe, d, feed_stop_min=stop), settings, tf,
                                     planned_end_min=recipe.quench_complete_min)
        rows.append(dict(detection_delay_min='not detected' if delay is None else delay,
                         NaOEt_fed_percent=100 * min(1.0, ((stop or recipe.feed_min)) / recipe.feed_min),
                         reaction_peak_C=float(nominal['reaction_peak'][0]),
                         reaction_peak_p99_C=float(np.percentile(mc['reaction_peak'], 99)),
                         max_by_planned_end_C=float(nominal['max_by_planned_end'][0]),
                         max_by_planned_end_p99_C=float(np.percentile(mc['max_by_planned_end'], 99)),
                         draws_over_35C_by_planned_end=int((mc['max_by_planned_end'] > M.T_LIMIT_C).sum())))
    return rows



# ---------------------------------------------------------------------------
# Parallel execution
# ---------------------------------------------------------------------------
def _call(task):
    func, args, kwargs = task
    return func(*args, **kwargs)


def run_tasks(tasks, workers=1):
    """Run a list of (function, args, kwargs) tasks, in parallel when workers > 1.

    Results are returned in the order of the tasks. Independent studies are spread over the
    available processor cores, which is what keeps the total run time short.
    """
    if workers > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            return list(pool.map(_call, tasks, chunksize=1))
    return [_call(t) for t in tasks]
