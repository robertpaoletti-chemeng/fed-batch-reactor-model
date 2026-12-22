"""Equipment checks (brief items 2 and 3), product isolation and the campaign plan (item 2).

Data sources:
  - Vessel dimensions and working volumes: Dynochem Scale-up System Data workbook
    (AE400, AE630 and AE1000, template IDs 3888 to 3890).
  - AE630 UA, mixing times and agitator power: Dynochem Mixing Web App 2.1.1 at 91 rpm and
    21 degC with SYLTHERM XLT at 15 degC (data/Dynochem_21C_Evidence/, data/Dynochem data .xlsx).
  - Isolation losses and stage times: data/Isolation spreadsheet.xlsx, read directly.
  - Other operation times: planning allowances, listed in OPS below.
"""
from pathlib import Path
from zipfile import ZipFile
import math
import xml.etree.ElementTree as ET

import numpy as np

import model as M

VESSELS = {   # name: (tank diameter m, min volume L, max volume L, impeller diameter m)
    'AE400': (0.771, 107.0, 564.0, 0.48),
    'AE630': (0.966, 209.0, 912.0, 0.60),
    'AE1000': (1.163, 363.0, 1574.0, 0.72),
}
MAX_WORKING_FILL = 0.75        # final batch volume must not exceed 75 % of the maximum volume
DYNOCHEM_MIXING_TIME_S = (5.5143, 7.8762)    # AE630 at initial and final fill, 91 rpm
DYNOCHEM_UA = M.UA_ANCHORS

# Durations of the operations around each batch. These are planning allowances, not measurements;
# the supporting references are listed in INPUTS_AND_SOURCES.md.
OPS = dict(line_checks_min=30.0, solvent_fill_flow_L_min=10.0, charge_A_min=30.0,
           dissolve_min=30.0, routine_clean_min=285.0, qualification_h=48.0,
           initial_clean_h=8.0, final_clean_h=8.0, contingency_batches=1,
           target_kg=56.0, available_days=60.0, validation_batches=3)


# ---------------------------------------------------------------------------
# Equipment
# ---------------------------------------------------------------------------
def vessel_check(recipe):
    """Initial and final fill of each candidate vessel against its working-volume limits."""
    v0 = M.M0_KG / M.RHO_KG_L
    v1 = (M.M0_KG + M.feed_mass_kg(recipe.equivalents)) / M.RHO_KG_L
    rows = []
    for name, (D, vmin, vmax, dimp) in VESSELS.items():
        ok_min = v0 >= vmin
        ok_max = v1 <= MAX_WORKING_FILL * vmax
        rows.append(dict(vessel=name, tank_diameter_m=D, min_volume_L=vmin, max_volume_L=vmax,
                         initial_volume_L=v0, final_volume_L=v1,
                         initial_fill_percent=100 * v0 / vmax, final_fill_percent=100 * v1 / vmax,
                         above_minimum=ok_min, within_75_percent=ok_max, suitable=ok_min and ok_max))
    return rows


def dynochem_min_feed_time(recipe):
    """Minimum safe feed time from the Dynochem heat balance, recalculated at the chosen temperature.

    t_min = n_NaOEt (dH1 + dH2) / [UA (T - T_jacket)], as in the Dynochem app. Agitator heat and
    the sensible heat of the feed are not included in this estimate.
    """
    q_J = M.N_A0 * recipe.equivalents * (M.BASE[7] + M.BASE[8]) * 1000
    out = {}
    for label, (V, UA) in zip(('initial_fill', 'final_fill'), DYNOCHEM_UA):
        dT = recipe.T_C - M.COOLANT_INLET_C
        out[label] = dict(volume_L=V, UA_W_K=UA, min_feed_min=q_J / (UA * dT * 60) if dT > 0 else math.inf)
    return out


def mixing_check(recipe):
    """Compare reaction time scales with the Dynochem bulk mixing time.

    tau1  half-life of deprotonation at the start of the feed
    tau2  half-life of ring closure of the salt
    tau3  half-life of impurity formation at the full feed concentration of NaOEt, which is the
          most severe local condition in the feed plume
    """
    Tc = np.array([recipe.T_C])
    k1, kr, k2, k3, *_ = M._kinetics(M.BASE[None, :], Tc, 'vanthoff')
    cA0 = M.N_A0 / (M.M0_KG / M.RHO_KG_L)
    c_feed = M.N_A0 * recipe.equivalents / (M.feed_mass_kg(recipe.equivalents) / M.RHO_KG_L)
    cB_end = M.N_A0 / 531.3
    tau1 = math.log(2) / (k1[0] * cA0) * 60
    tau2 = math.log(2) / k2[0] * 60
    tau3_plume = math.log(2) / (k3[0] * c_feed) * 60
    tmix = max(DYNOCHEM_MIXING_TIME_S)
    return dict(bulk_mixing_time_s=tmix, deprotonation_half_life_s=tau1,
                ring_closure_half_life_s=tau2, impurity_half_life_in_feed_plume_s=tau3_plume,
                Da_deprotonation=tmix / tau1, Da_impurity_in_plume=tmix / tau3_plume,
                feed_concentration_mol_L=c_feed, B_concentration_end_mol_L=cB_end,
                conclusion=('Deprotonation (half-life about 1 s) is faster than bulk mixing (about 8 s), so the '
                            'feed should enter sub-surface near the impeller. Impurity formation is roughly '
                            '1000 times slower than mixing even at the full feed concentration, so local '
                            'excess NaOEt in the feed plume cannot form measurable C.'))


def prefeed_cooling_min(T_target, T_start=25.0, settings=M.Settings()):
    """Time (min) to cool the initial charge from 25 degC to the set-point before the feed starts.

    Analytical solution of m cp dT/dt = -G (T - Tj) + P, with the jacket at 15 degC and the
    agitator running.
    """
    m = M.M0_KG
    V = m / settings.rho_kg_L
    G = float(M.conductance_W_K(V, settings))
    T_eq = settings.coolant_C + settings.agitator_W / G
    if T_target >= T_start:
        return 0.0
    if T_target <= T_eq:
        return math.inf
    tau_s = m * settings.cp_kJ_kg_K * 1000 / G
    return tau_s * math.log((T_start - T_eq) / (T_target - T_eq)) / 60


# ---------------------------------------------------------------------------
# Isolation spreadsheet
#
# The workbook is read with the standard library, using the values Excel last calculated, so no
# additional packages are needed.
# ---------------------------------------------------------------------------
_NS = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main',
       'r': 'http://schemas.openxmlformats.org/officeDocument/2006/relationships',
       'p': 'http://schemas.openxmlformats.org/package/2006/relationships'}


def read_xlsx_values(path, sheet_name):
    """Return {cell reference: value} for one worksheet."""
    with ZipFile(path) as z:
        wb = ET.fromstring(z.read('xl/workbook.xml'))
        rels = ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        target = {r.get('Id'): r.get('Target') for r in rels.findall('p:Relationship', _NS)}
        sheet = next(s for s in wb.findall('m:sheets/m:sheet', _NS) if s.get('name') == sheet_name)
        rid = sheet.get('{%s}id' % _NS['r'])
        xml = ET.fromstring(z.read('xl/' + target[rid].lstrip('/').replace('xl/', '')))
        shared = []
        if 'xl/sharedStrings.xml' in z.namelist():
            sst = ET.fromstring(z.read('xl/sharedStrings.xml'))
            shared = [''.join(t.text or '' for t in si.iter('{%s}t' % _NS['m'])) for si in sst.findall('m:si', _NS)]
    cells = {}
    for c in xml.iter('{%s}c' % _NS['m']):
        v = c.find('m:v', _NS)
        if v is None:
            continue
        typ = c.get('t')
        if typ == 's':
            cells[c.get('r')] = shared[int(v.text)]
        elif typ in ('str', 'inlineStr', 'b'):
            cells[c.get('r')] = v.text
        else:
            cells[c.get('r')] = float(v.text)
    return cells


def load_isolation(path):
    """Read the isolation stages, losses and transfer rate from the 'Isolation' sheet (rows 13-16)."""
    c = read_xlsx_values(path, 'Isolation')
    transfer_flow = c['B8']
    stop_allow = c['F13'] - c['B7'] / c['B8']          # F13 holds the stopping allowance + volume / flow
    stages = []
    for row in (13, 14, 15, 16):
        stages.append(dict(name=c[f'A{row}'], loss_fraction=c[f'B{row}'], minutes=c[f'F{row}'],
                           basis=c.get(f'G{row}', '')))
    recovery = math.prod(1 - s['loss_fraction'] for s in stages)
    return dict(source=str(path), transfer_flow_L_min=transfer_flow, stopping_allowance_min=stop_allow,
                stages=stages, overall_recovery=recovery,
                spreadsheet_B_at_QC_mol=c['B3'], spreadsheet_batches=c['B6'])


# ---------------------------------------------------------------------------
# Campaign
# ---------------------------------------------------------------------------
def batch_steps(recipe, iso, final_volume_L, stage_minutes=None):
    """Steps of one batch in order, as (description, minutes, equipment).

    stage_minutes optionally replaces the duration of named isolation stages (worst case).
    """
    t_cool = prefeed_cooling_min(recipe.T_C)
    transfer = final_volume_L / iso['transfer_flow_L_min']
    steps = [
        ('Line checks and set-up', OPS['line_checks_min'], 'reactor'),
        ('Charge 400 L solvent', M.V_SOLVENT_REACTOR_L / OPS['solvent_fill_flow_L_min'], 'reactor'),
        ('Charge 22 kg A and dissolve', OPS['charge_A_min'] + OPS['dissolve_min'], 'reactor'),
        (f'Cool charge 25 -> {recipe.T_C:g} C', t_cool, 'reactor'),
        ('NaOEt feed', recipe.feed_min, 'reactor'),
        ('Hold to IPC sample', recipe.sample_min - recipe.feed_min, 'reactor'),
        ('Hold for QC result', recipe.qc_turnaround_min, 'reactor'),
        ('Quench (neutralise base)', recipe.quench_min, 'reactor'),
        ('Transfer to isolation', transfer, 'reactor'),
        ('Reactor routine clean', OPS['routine_clean_min'], 'reactor'),
    ]
    for s in iso['stages'][1:]:
        steps.append((s['name'], (stage_minutes or {}).get(s['name'], s['minutes']), 'isolation'))
    return steps


def campaign_plan(recipe, B_mol_per_batch, iso, final_volume_L, recovery=None, contingency=None,
                  stage_minutes=None):
    """Number of batches and campaign duration.

    The schedule is serial: qualification and initial cleaning, then each batch in turn, then the
    final clean. Isolation of a batch is not overlapped with the next reaction, which makes the
    estimate conservative. One contingency batch is included in the schedule.
    recovery, contingency and stage_minutes override the base case (used for the worst case).
    """
    recovery = iso['overall_recovery'] if recovery is None else recovery
    contingency = OPS['contingency_batches'] if contingency is None else contingency
    kg = B_mol_per_batch * M.MW['B'] / 1000 * recovery
    needed = math.ceil(OPS['target_kg'] / kg)
    batches = max(OPS['validation_batches'], needed)
    scheduled = batches + contingency
    steps = batch_steps(recipe, iso, final_volume_L, stage_minutes)
    batch_h = sum(s[1] for s in steps) / 60
    total_h = OPS['qualification_h'] + OPS['initial_clean_h'] + scheduled * batch_h + OPS['final_clean_h']
    sens = []
    for rec in (0.75, 0.80, 0.85, 0.90, iso['overall_recovery'], 0.95, 0.97):
        k = B_mol_per_batch * M.MW['B'] / 1000 * rec
        n = max(3, math.ceil(OPS['target_kg'] / k))
        sens.append(dict(recovery=rec, kg_per_batch=k, batches_needed=n,
                         campaign_days=(OPS['qualification_h'] + OPS['initial_clean_h']
                                        + (n + OPS['contingency_batches']) * batch_h + OPS['final_clean_h']) / 24))
    return dict(B_mol_per_batch_basis=B_mol_per_batch, B_kg_in_solution=B_mol_per_batch * M.MW['B'] / 1000,
                overall_recovery=recovery, contingency_batches_used=contingency, isolated_kg_per_batch=kg,
                batches_needed_for_56kg=needed, batches_planned=batches,
                validation_batches_counted=OPS['validation_batches'],
                contingency_batches=contingency, batches_scheduled=scheduled,
                isolated_kg_planned=batches * kg, batch_hours=batch_h, campaign_hours=total_h,
                campaign_days=total_h / 24, fits_60_days=total_h / 24 <= OPS['available_days'],
                minimum_recovery_for_planned_batches=OPS['target_kg'] / (batches * B_mol_per_batch * M.MW['B'] / 1000),
                steps=[dict(step=s, minutes=m, equipment=e) for s, m, e in steps],
                recovery_sensitivity=sens, operations_allowances=OPS)


# ---------------------------------------------------------------------------
# GMP campaign calendar
# ---------------------------------------------------------------------------
# campaign_plan() gives the shortest continuous schedule. The calendar below adds the activities
# a GMP campaign also needs, with production run 24 h a day on 5 days a week. The durations are
# planning estimates; the references show that each activity is required, not how long it takes.
WORKING_DAYS_PER_WEEK = 5
CALENDAR_ACTIVITIES = (
    # (activity, working days or None if taken from the plan, basis)
    ('Raw material receipt and release testing (A, NaOEt, NMP, ethanol incl. Karl Fischer water)', 5.0,
     'ICH Q7 section 7.3 requires incoming materials to be tested before use [R9]'),
    ('Qualification check of the AE630 and isolation equipment', 5.0,
     'About 5 days for installation verification after mechanical completion [R18]; ICH Q7 section 12.3 [R9]'),
    ('Initial clean and cleaning verification results', 2.33,
     '8 h clean plus 2 days for analysis of cleaning samples (planning allowance); cleaning must be verified [R10]'),
    ('Production batches, reaction and isolation (serial)', None,
     'Batch steps from campaign_plan(); 24 h operation on working days'),
    ('Investigation of one failed batch before the contingency batch', 5.0,
     'Deviation investigation required by ICH Q7 section 2.5 [R9]; duration assumed'),
    ('Final clean and cleaning validation analysis', 3.33,
     '8 h clean plus 3 days analysis; C is genotoxic, so residues are held to a low limit [R11]'),
    ('Release testing of the last batch', 5.0,
     'ICH Q7 section 11 requires each batch to be tested and released [R9]; duration assumed'),

)


def production_hours(plan, overlap=False):
    """Time to produce all scheduled batches.

    Serial: each batch is reacted and isolated before the next starts. Overlapped: the next
    reaction starts once the reactor is free, while the previous batch is isolated in the
    filter-dryer, so the slower of the two stages sets the pace.
    """
    reactor_h = sum(s['minutes'] for s in plan['steps'] if s['equipment'] == 'reactor') / 60
    isolation_h = sum(s['minutes'] for s in plan['steps'] if s['equipment'] == 'isolation') / 60
    n = plan['batches_scheduled']
    if not overlap:
        return n * (reactor_h + isolation_h)
    return reactor_h + (n - 1) * max(reactor_h, isolation_h) + isolation_h


def campaign_calendar(plan, failed_batches=1, overlap=False):
    """Campaign length in calendar days when the activities around production are included.
    One investigation is allowed for each failed batch."""
    rows = []
    working_days = 0.0
    for name, days, basis in CALENDAR_ACTIVITIES:
        if days is None:
            days = production_hours(plan, overlap) / 24
            if overlap:
                name = name.replace('(serial)', '(isolation overlapped with the next reaction)')
        elif name.startswith('Investigation'):
            days = days * failed_batches
        working_days += days
        rows.append(dict(activity=name, working_days=days, basis=basis))
    calendar_days = working_days * 7 / WORKING_DAYS_PER_WEEK
    return dict(rows=rows, working_days=working_days, calendar_days=calendar_days,
                available_days=OPS['available_days'], spare_days=OPS['available_days'] - calendar_days,
                spare_batches=int((OPS['available_days'] - calendar_days) * WORKING_DAYS_PER_WEEK / 7
                                  // (plan['batch_hours'] / 24)))



# ---------------------------------------------------------------------------
# Quench
# ---------------------------------------------------------------------------
MW_ACETIC = 60.05            # g/mol
RHO_ACETIC = 1.049           # kg/L at 20 degC [R6]
DH_NEUTRALISATION = 57.0     # kJ/mol, strong acid with strong base [R6]; an upper bound here
QUENCH_EXCESS = 1.2          # acid charged as 120 % of the largest base inventory


def quench_plan(vals, ok, final_mass_kg, settings=M.Settings()):
    """Acetic acid needed to stop the reaction, and the resulting temperature rise.

    At the quench the basic species are the remaining NaOEt, the sodium salt of A and the sodium
    salt of C. Acetic acid (pKa 4.8) protonates all three, which removes ethoxide completely, so
    deprotonation (R1) and ethanolysis (R3) stop and C : B is fixed from that moment. The salt of A
    becomes A again, which is consistent with counting A + A_salt in the IPC.
    """
    base = vals['NaOEt_at_quench'] + vals.get('A_salt_at_quench', 0.0) + vals.get('C_at_quench', 0.0)
    base = base[ok] if ok is not None else base
    worst = float(np.max(base))
    acid_mol = QUENCH_EXCESS * worst
    dT = acid_mol * DH_NEUTRALISATION / (final_mass_kg * settings.cp_kJ_kg_K)
    return dict(base_to_neutralise_mol_p50=float(np.percentile(base, 50)), base_to_neutralise_mol_max=worst,
                acetic_acid_mol=acid_mol, acetic_acid_kg=acid_mol * MW_ACETIC / 1000,
                acetic_acid_L=acid_mol * MW_ACETIC / 1000 / RHO_ACETIC,
                adiabatic_temperature_rise_C=dT,
                basis=('Neutralise all base with 120 % of the largest base inventory found in the confirmation draws; '
                       'heat of neutralisation taken as 57 kJ/mol, an upper bound for a weak acid.'))


# Worst case: every planning input at the unfavourable end of its published or assumed range
WORST_CASE = dict(
    recovery=0.75,                       # lowest published isolated yield [R14]
    failed_batches=1,                    # one batch fails, is investigated and replaced (the planned contingency)
    stage_minutes={'Separation': 480.0,  # filtration twice as long as the base case
                   'Drying and handling': 24 * 60 + 30.0},   # upper drying time reported in [R13]
)


def worst_case_campaign(recipe, B_mol_per_batch, iso, final_volume_L, failed_batches=None):
    """Campaign when recovery is at the lowest published value, isolation is slow and batches fail.

    Returns the plan and the calendars for serial and overlapped operation.
    """
    fb = WORST_CASE['failed_batches'] if failed_batches is None else failed_batches
    plan = campaign_plan(recipe, B_mol_per_batch, iso, final_volume_L, recovery=WORST_CASE['recovery'],
                         contingency=fb, stage_minutes=WORST_CASE['stage_minutes'])
    cal = campaign_calendar(plan, failed_batches=fb)
    cal_overlap = campaign_calendar(plan, failed_batches=fb, overlap=True)
    return plan, cal, cal_overlap
