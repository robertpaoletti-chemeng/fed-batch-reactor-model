"""Group 6 - figures for the report: single batch curves, condition scan, tolerance sweep,
campaign Gantt chart, uncertainty bands, pass rate against sample time, parameter sensitivity
and the cooling-failure study. Red is reserved for specification limits."""
import numpy as np

import model as M

BLUE, GREEN, AMBER, GREY, RED = '#2E6F9E', '#1B8A6B', '#E0A72F', '#767676', '#C0392B'  # red = limits


def _plt():
    """Import matplotlib with a non-interactive backend and apply the common style."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.grid': True, 'grid.alpha': .25})
    return plt


def _markers(ax, recipe, y=None, labels=True):
    """Mark the end of feed, sample, QC result and quench times on an axis."""
    for t, lab in ((recipe.feed_min, 'feed ends'), (recipe.sample_min, 'sample'),
                   (recipe.qc_result_min, 'QC result'), (recipe.quench_complete_min, 'quench')):
        ax.axvline(t, color='grey', ls=':', lw=1)
        if labels and y is not None:
            ax.text(t, y, ' ' + lab, rotation=90, va='top', fontsize=7, color='#444444')


def single_batch_curves(out, res, fail_cases, recipe, window):
    """Species amounts, IPC and impurity, and reactor temperature for one nominal batch."""
    plt = _plt()
    t = res['t']
    sp = res['species']
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(16, 4.8))
    for key, lab, col in (('A', 'A', BLUE), ('NaOEt', 'NaOEt', GREY), ('A_salt', 'A salt', AMBER),
                          ('B', 'B', GREEN), ('C_salt', 'Impurity C (salt)', RED)):
        a1.plot(t, sp[key][:, 0], label=lab, color=col)
    a1.set(xlim=(0, recipe.quench_complete_min + 120), xlabel='Time from start of feed (min)',
           ylabel='Amount (mol)', title='Species vs time (normal operation)')
    _markers(a1, recipe)
    a1.legend(fontsize=8, frameon=False, loc='center right')
    a2.plot(t, M.ipc_percent(res)[:, 0], color=BLUE, label='A + A salt remaining (IPC, %)')
    a2.plot(t, M.impurity_percent(res)[:, 0], color=RED, label='C : B (mol %)')
    a2.axhline(M.IPC_LIMIT_PERCENT, color=BLUE, ls='--', lw=1.2, label='IPC limit 1 %')
    a2.axhline(M.IMPURITY_LIMIT_PERCENT, color=RED, ls='--', lw=1.2, label='C:B limit 1.75 %')
    a2.axvspan(window['IPC_reached_min'], min(window['impurity_limit_reached_min'], 3000), color=GREEN, alpha=.07,
               label=f"window {window['window_min'] / 60:.1f} h")
    _markers(a2, recipe, y=9.5)
    a2.set(ylim=(0, 10), xlim=(0, 1500), xlabel='Time from start of feed (min)', ylabel='%',
           title='IPC and impurity (window between the two limits)')
    a2.legend(fontsize=8, frameon=False, loc='upper center', bbox_to_anchor=(.5, -.18), ncol=2)
    a3.plot(t, res['T'][:, 0], color=BLUE, label='normal operation (T controlled)')
    styles = (('brief_15C_jacket_until_failure', 'cooling lost at half feed, feed continues', AMBER, '-'),
              ('controlled_at_setpoint_until_failure', 'same, but T held at set-point before loss', GREY, '--'),
              ('feed_stopped_15min_after_failure', 'cooling lost, feed stopped 15 min later', GREEN, '-'))
    for key, lab, col, ls in styles:
        r = fail_cases[key]['res']
        a3.plot(r['t'], r['T'][:, 0], color=col, ls=ls, label=lab)
    a3.axhline(M.T_LIMIT_C, color=RED, ls='--', lw=1.2, label='35 C limit')
    a3.axvline(recipe.feed_min / 2, color='grey', ls=':')
    a3.set(xlim=(0, 1440), xlabel='Time from start of feed (min)', ylabel='Reactor temperature (C)',
           title='Reactor temperature')
    a3.legend(fontsize=8, frameon=False, loc='upper center', bbox_to_anchor=(.5, -.18), ncol=2)
    fig.tight_layout()
    fig.savefig(out / 'single_batch_curves.png', dpi=150, bbox_inches='tight')
    plt.close(fig)


def condition_scan_plot(out, rows, recipe):
    """Item 4b: spare time between the quench and the impurity limit when sampling at the
    earliest passing time. One panel per feed time; temperature against NaOEt equivalents."""
    plt = _plt()
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list('margin', [AMBER, '#F2F2F2', BLUE])
    feeds = sorted({r['feed_min'] for r in rows})
    temps = sorted({r['T_C'] for r in rows})
    eqs = sorted({r['equivalents'] for r in rows})
    fig, axes = plt.subplots(1, len(feeds), figsize=(4 * len(feeds), 5.2), sharey=True)
    for ax, feed in zip(np.atleast_1d(axes), feeds):
        d = {(r['T_C'], r['equivalents']): r for r in rows if r['feed_min'] == feed}
        grid = np.array([[d[(T, e)]['spare_time_after_quench_min'] / 60 for e in eqs] for T in temps])
        im = ax.imshow(np.clip(np.nan_to_num(grid, nan=-10, posinf=24, neginf=-10), -10, 24), origin='lower',
                       aspect='auto', cmap=cmap, vmin=-10, vmax=24)
        ax.grid(False)
        for i, T in enumerate(temps):
            for j, e in enumerate(eqs):
                r = d[(T, e)]
                v = grid[i, j]
                txt = 'no IPC' if not np.isfinite(r['IPC_reached_min']) else ('>24' if v > 24 else f'{v:.0f}')
                if r['cooling_margin_kW'] < 0:
                    txt = 'cool'
                chosen = (T == recipe.T_C and abs(e - recipe.equivalents) < 1e-9 and feed == recipe.feed_min)
                ax.text(j, i, txt, ha='center', va='center', fontsize=6.5,
                        fontweight='bold' if chosen else 'normal', color='#222222')
                if chosen:
                    ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, ec=RED, lw=2))
        ax.set(xticks=range(len(eqs)), xticklabels=[f'{x:.3f}' for x in eqs],
               yticks=range(len(temps)), yticklabels=[f'{x:.0f}' for x in temps],
               xlabel='NaOEt equivalents', title=f'{feed:.0f} min feed')
        ax.tick_params(axis='x', labelrotation=90)
    np.atleast_1d(axes)[0].set_ylabel('Reaction temperature (C)')
    fig.suptitle('Condition scan (nominal kinetics): spare hours between quench and the C:B limit when sampling '
                 'at the earliest passing time\n"cool" = 15 C jacket cannot hold the temperature; '
                 '"no IPC" = A never reaches 1 %; red box = selected recipe', y=1.04)
    fig.colorbar(im, ax=list(np.atleast_1d(axes)), label='Spare time (h); negative = impurity fails', shrink=.85)
    fig.savefig(out / 'condition_scan.png', dpi=150, bbox_inches='tight')
    plt.close(fig)


def tolerance_sweep_plot(out, rows, target):
    """Item 6: percentage of batches failing for each NaOEt concentration SD and temperature SD."""
    plt = _plt()
    cvs = sorted({r['concentration_SD'] for r in rows})
    sds = sorted({r['temperature_SD_C'] for r in rows})
    panels = [(0.0, 'Nominal kinetics'), (0.15, 'With 15 % kinetic/thermal uncertainty')]
    panels = [pn for pn in panels if any(r['kinetic_CV'] == pn[0] for r in rows)]
    fig, axes = plt.subplots(1, len(panels), figsize=(6 * len(panels), 5), sharey=True, squeeze=False)
    axes = axes[0]
    vmax = max(10., 100 * max(1 - r['pass_fraction'] for r in rows))
    for ax, (kin, title) in zip(axes, panels):
        d = {(r['concentration_SD'], r['temperature_SD_C']): r for r in rows if r['kinetic_CV'] == kin}
        grid = np.array([[100 * (1 - d[(cv, sd)]['pass_fraction']) for cv in cvs] for sd in sds])
        im = ax.imshow(grid, origin='lower', aspect='auto', cmap='Blues', vmin=0, vmax=vmax)
        ax.grid(False)
        for i, sd in enumerate(sds):
            for j, cv in enumerate(cvs):
                ok = d[(cv, sd)]['pass_fraction'] >= target
                ax.text(j, i, f'{grid[i, j]:.1f}%', ha='center', va='center', fontsize=8.5,
                        fontweight='bold' if ok else 'normal',
                        color='white' if grid[i, j] > .6 * vmax else '#222222')
        ax.set(xticks=range(len(cvs)), xticklabels=[f'{100 * x:g}%' for x in cvs], yticks=range(len(sds)),
               yticklabels=[f'{x:g}' for x in sds], xlabel='NaOEt solution concentration SD (relative)', title=title)
    axes[0].set_ylabel('Reaction temperature SD (C)')
    fig.suptitle(f'Tolerance sweep: batches failing any specification (paired draws in every cell; '
                 f'bold = at least {100 * target:g} % pass)', y=1.02)
    fig.tight_layout()
    fig.colorbar(im, ax=list(axes), label='Batches failing (%)', shrink=.9)
    fig.savefig(out / 'tolerance_sweep.png', dpi=150, bbox_inches='tight')
    plt.close(fig)


def campaign_gantt(out, plan, calendar):
    """GMP campaign calendar as a Gantt chart, with the breakdown of a single batch underneath."""
    plt = _plt()
    colours = [GREY, '#C8C8C8', '#C8C8C8', '#A9C6E2', '#8FB8DE', BLUE, AMBER, RED, '#BBBBBB', '#C8C8C8',
               GREEN, '#7FC8B0', '#B5E0D2']
    steps = plan['steps']
    ops = plan['operations_allowances']
    week = 7 / 5                                   # working days to calendar days
    batch_d = plan['batch_hours'] / 24 * week
    acts = calendar['rows']
    # Order on the chart: pre-campaign activities, planned batches, investigation, contingency batch,
    # final clean, release of the last batch
    rows, bars = [], []
    t = 0.0
    for a in acts[:3]:
        rows.append(a['activity'].split(' (')[0])
        bars.append((t, a['working_days'] * week, '#C8C8C8', '///'))
        t += a['working_days'] * week
    n_plan = plan['batches_planned']
    for b in range(n_plan):
        rows.append(f'Batch {b + 1}' + (' (validation)' if b < ops['validation_batches'] else ''))
        bars.append((t, batch_d, BLUE, None))
        t += batch_d
    rows.append(acts[4]['activity'].split(' before')[0])
    bars.append((t, acts[4]['working_days'] * week, AMBER, '///'))
    t += acts[4]['working_days'] * week
    for b in range(plan['contingency_batches']):
        rows.append(f'Batch {n_plan + b + 1} (contingency)')
        bars.append((t, batch_d, '#8FB8DE', None))
        t += batch_d
    for a in acts[5:]:
        rows.append(a['activity'])
        bars.append((t, a['working_days'] * week, '#C8C8C8', '///'))
        t += a['working_days'] * week
    fig, (ax, axb) = plt.subplots(2, 1, figsize=(12, 8.2), gridspec_kw={'height_ratios': [2.4, 1]})
    for i, (left, width, col, hatch) in enumerate(bars):
        ax.barh(i, width, left=left, color=col, hatch=hatch, edgecolor='white', height=.6)
    ax.axvline(ops['available_days'], color=RED, ls='--', lw=1.2)
    ax.text(ops['available_days'], len(rows) - .5, ' 60-day limit', color=RED, fontsize=8, va='center')
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel('Calendar days (production 24 h a day, 5 days a week)')
    ax.set_xlim(0, ops['available_days'] * 1.08)
    ax.grid(axis='y', visible=False)
    ax.set_title(f"GMP campaign: {n_plan} batches + {plan['contingency_batches']} contingency, "
                 f"{calendar['calendar_days']:.0f} calendar days of {ops['available_days']:g}; "
                 f"{plan['isolated_kg_planned']:.1f} kg isolated B planned", fontsize=10.5)
    t1 = 0.0
    for k, s_ in enumerate(steps):
        dur = s_['minutes'] / 60
        axb.barh(0, dur, left=t1, color=colours[k % len(colours)], height=.5, label=s_['step'], edgecolor='white', lw=.5)
        if dur >= 1.2:
            axb.text(t1 + dur / 2, 0, f'{dur:.1f}', ha='center', va='center', fontsize=7.5)
        t1 += dur
    axb.set_yticks([])
    axb.set_xlabel('Time (hours), one batch (reactor steps then isolation steps)')
    axb.grid(axis='y', visible=False)
    axb.set_title(f'One batch = {t1:.1f} h', fontsize=10.5)
    axb.legend(loc='upper center', bbox_to_anchor=(.5, -.45), ncol=4, fontsize=7.5, frameon=False)
    fig.tight_layout()
    fig.savefig(out / 'campaign_gantt.png', dpi=150, bbox_inches='tight')
    plt.close(fig)


def uncertainty_bands(out, res, recipe, ok):
    """Item 5: percentile bands of the IPC result and C : B across the confirmation draws."""
    plt = _plt()
    t = res['t']
    sel = t <= recipe.quench_complete_min + 600
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4))
    for ax, y, lim, col, lab in ((axes[0], M.ipc_percent(res), M.IPC_LIMIT_PERCENT, BLUE, 'A + A salt (% of charge)'),
                                 (axes[1], M.impurity_percent(res), M.IMPURITY_LIMIT_PERCENT, RED, 'C : B (mol %)')):
        q = np.percentile(y[sel], [1, 5, 50, 95, 99], axis=1)
        ax.fill_between(t[sel], q[0], q[4], color=col, alpha=.12, label='1-99 %')
        ax.fill_between(t[sel], q[1], q[3], color=col, alpha=.25, label='5-95 %')
        ax.plot(t[sel], q[2], color=col, label='median')
        ax.axhline(lim, color=RED, ls='--', lw=1.2, label='limit')
        _markers(ax, recipe)
        ax.set(xlabel='Time from start of feed (min)', ylabel=lab)
        ax.legend(fontsize=8, frameon=False)
    axes[0].set(yscale='log', ylim=(1e-3, 100), title='IPC analyte across draws')
    axes[1].set(ylim=(0, 3), title='Impurity ratio across draws')
    fig.suptitle(f'Confirmation Monte Carlo ({len(ok)} draws, 15 % parameters + operating variation): '
                 f'{ok.sum()} pass', y=1.02)
    fig.tight_layout()
    fig.savefig(out / 'uncertainty_bands.png', dpi=150, bbox_inches='tight')
    plt.close(fig)


def pass_vs_sample_time(out, curves, target, sample_min=None):
    """Pass fraction of the confirmation draws as a function of the IPC sample time. Each curve is
    (label, times, pass fraction); the chosen sample time is marked once."""
    plt = _plt()
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for (lab, times, curve), col, ls in zip(curves, (BLUE, AMBER, GREY), ('-', '--', '-.')):
        ax.plot(times, 100 * curve, color=col, ls=ls, label=lab)
    if sample_min is not None:
        ax.axvline(sample_min, color=GREY, ls=':', lw=1)
        ax.text(sample_min + 6, 4, f'sample at {sample_min:g} min', fontsize=8, color=GREY)
    ax.axhline(100 * target, color=RED, ls='--', lw=1.2, label=f'{100 * target:g} % target')
    ax.set(xlim=(200, 900), ylim=(0, 101), xlabel='IPC sample time from start of feed (min)',
           ylabel='Batches passing (%)', title='Pass rate against IPC sample time (1000 draws)')
    ax.legend(fontsize=8, frameon=False, loc='lower right')
    fig.tight_layout()
    fig.savefig(out / 'pass_vs_sample_time.png', dpi=150, bbox_inches='tight')
    plt.close(fig)


def qc_delay_plot(out, post_rows, target, recommended_T=None):
    """Pass fraction against a late QC result, for each post-sample temperature action."""
    plt = _plt()
    fig, ax = plt.subplots(figsize=(8, 4.0))
    cols = (GREY, BLUE, GREEN, AMBER, RED)
    for row, col in zip(post_rows, cols):
        keys = [k for k in row if k.startswith('pass_if_QC_late_')]
        h = [float(k[len('pass_if_QC_late_'):-1]) for k in keys]
        y = [100 * float(row[k]) for k in keys]
        lw = 2.2 if recommended_T is not None and float(row['post_sample_T_C']) == recommended_T else 1.3
        ax.plot(h, y, marker='o', ms=3.5, lw=lw, color=col, label=row['action'])
    ax.axhline(100 * target, color=RED, ls='--', lw=1.0, label=f'{100 * target:g} % target')
    ax.set(xlim=(0, 8), ylim=(40, 101), xlabel='QC result later than planned (h)',
           ylabel='Batches passing at quench (%)',
           title='Effect of a late QC result for each post-sample action (1000 draws)')
    ax.legend(fontsize=8, frameon=False, loc='lower left')
    fig.tight_layout()
    fig.savefig(out / 'qc_delay_post_sample.png', dpi=150, bbox_inches='tight')
    plt.close(fig)


def sensitivity_ranking(out, rows):
    """Item 5: Spearman rank correlations between each parameter and the key results."""
    plt = _plt()
    pretty = {'k1f25': '$k_{1f}$', 'k225': '$k_2$', 'k325': '$k_3$', 'Ea1_J': '$E_{a1}$', 'Ea2_J': '$E_{a2}$',
              'Ea3_J': '$E_{a3}$', 'Keq25': '$K_{eq}$', 'dH1_kJ': r'$\Delta H_1$', 'dH2_kJ': r'$\Delta H_2$',
              'dH3_kJ': r'$\Delta H_3$'}
    names = [pretty.get(r['parameter'], r['parameter']) for r in rows]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, key, title in ((axes[0], 'rho_IPC_time', 'Time to reach IPC'),
                           (axes[1], 'rho_impurity_limit_time', 'Time to reach C:B limit'),
                           (axes[2], 'rho_cooling_margin', 'Minimum cooling margin')):
        v = [r[key] for r in rows]
        ax.barh(names, v, color=[BLUE if x >= 0 else AMBER for x in v])
        ax.axvline(0, color='k', lw=.8)
        ax.set(xlim=(-1, 1), title=title, xlabel='Spearman rank correlation')
    axes[0].invert_yaxis()
    fig.suptitle('Which uncertain parameters drive the result (1000 draws, 15 % standard error on each)', y=1.02)
    fig.tight_layout()
    fig.savefig(out / 'sensitivity_ranking.png', dpi=150, bbox_inches='tight')
    plt.close(fig)


def cooling_failure_plot(out, cases, mc, timing, recipe):
    """Item 8: undetected loss of cooling after half of the NaOEt has been fed."""
    plt = _plt()
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
    a1, a2, a3 = axes
    for key, lab, col, ls in (('brief_15C_jacket_until_failure', 'brief case: 15 C jacket, feed + agitator continue', AMBER, '-'),
                              ('no_agitator_heat', 'same, agitator heat excluded', BLUE, '-'),
                              ('controlled_at_setpoint_until_failure', 'held at set-point until the failure', GREY, '--'),
                              ('feed_stopped_15min_after_failure', 'feed stopped 15 min after failure', GREEN, '-')):
        r = cases[key]['res']
        a1.plot(r['t'] / 60, r['T'][:, 0], color=col, ls=ls, label=lab)
    a1.axhline(M.T_LIMIT_C, color=RED, ls='--', lw=1.2, label='35 C')
    a1.axvline(recipe.feed_min / 120, color='grey', ls=':')
    a1.set(xlabel='Hours from start of feed', ylabel='Temperature (C)', title='Nominal parameters', xlim=(0, 24))
    a1.legend(fontsize=7.5, frameon=False, loc='lower right')
    r = mc['res']
    q = np.percentile(r['T'], [1, 50, 99], axis=1)
    a2.fill_between(r['t'] / 60, q[0], q[2], color=AMBER, alpha=.25, label='1-99 % of draws')
    a2.plot(r['t'] / 60, q[1], color=AMBER, label='median')
    a2.plot(r['t'] / 60, r['T'].max(axis=1), color=AMBER, ls=':', lw=1, label='highest draw')
    a2.axhline(M.T_LIMIT_C, color=RED, ls='--', lw=1.2)
    for t, lab in ((recipe.feed_min / 60, 'feed ends'), (recipe.quench_complete_min / 60, 'planned quench')):
        a2.axvline(t, color='grey', ls=':')
        a2.text(t, 16, ' ' + lab, rotation=90, va='bottom', fontsize=7)
    a2.set(xlabel='Hours from start of feed', ylabel='Temperature (C)', xlim=(0, 24),
           title=f'Monte Carlo ({len(r["T"][0])} draws)')
    a2.legend(fontsize=8, frameon=False, loc='lower right')
    fr = [row['failure_fraction_of_feed'] for row in timing]
    a3.plot(fr, [row['reaction_peak_C'] for row in timing], 'o-', color=AMBER, label='reaction-driven peak')
    a3.plot(fr, [row['max_by_planned_end_C'] for row in timing], 's--', color=GREY, label='max by planned quench')
    a3.axhline(M.T_LIMIT_C, color=RED, ls='--', lw=1.2)
    a3.axvline(0.5, color='grey', ls=':')
    a3.set(xlabel='Fraction of NaOEt fed when cooling is lost', ylabel='Temperature (C)',
           title='When the failure happens matters')
    a3.legend(fontsize=8, frameon=False)
    fig.suptitle('Undetected cooling failure (no heat loss to surroundings, no vessel heat capacity)', y=1.02)
    fig.tight_layout()
    fig.savefig(out / 'cooling_failure.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
