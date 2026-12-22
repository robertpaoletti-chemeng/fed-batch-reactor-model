# The purpose of this file is to demonstrate that the reactor model is solving the mathematical equations correctly, 
# rather than simply producing results that look reasonable

"""Numerical verification of the reactor model.

Each check raises an AssertionError on failure, so run_all.py stops before any results are
written. The checks confirm that the equations are solved correctly; they do not validate the
kinetic model against experimental data.

  1. Each reaction conserves mass (molecular weights x stoichiometric matrix = 0).
  2. The batch solver agrees with the independent eight-species reference solver (odeint at
     tight tolerances), for nominal and randomly perturbed parameters, in both controlled
     operation and the cooling-failure energy balance.
  3. The reference solver conserves Na, Cl, the organic skeleton, total mass and energy.
  4. Exact solutions are reproduced: the adiabatic temperature rise at complete conversion and
     the analytical pre-feed cooling time.
  5. The IPC analyte A + A_salt never increases, since d(A + A_salt)/dt = -k2[A_salt] <= 0.
  6. Tightening the solver tolerance has a negligible effect on the study results.
  7. Exact solutions recommended in Tutorial 3: a first-order batch reaction (ring closure alone),
     a second-order batch reaction (deprotonation alone), the equilibrium constant being reproduced
     at long times, and the pH of pure water (7.00 at 25 degC) with the same BDF integrator.
"""
# Import the tools used to adjust test conditions and solve the differential equations
from dataclasses import replace

import numpy as np
from scipy.integrate import odeint, solve_ivp

import model as M
import studies as S
import equipment_campaign as E


# Main reactor solver is compared to a separate reference solver under the same operating conditions
# Agreement between the two helps check that the faster numerical method is implemented correctly
def _compare_normal(recipe, p, settings):
    """Largest species difference and IPC time difference between the two solvers."""
    # A single batch is set up with the chosen recipe and kinetic parameters
    batch = M.Batch(params=p[None, :], equivalents=np.array([recipe.equivalents]),
                    T_set=np.array([recipe.T_C]), T0=np.array([recipe.T_C]), feed_min=recipe.feed_min)
     # Run both solvers over the same period and compare their predictions
    fast = M.simulate(batch, 1200.0, settings)
    ref = M.reference_solve(recipe, p, settings, t_end=1200.0)
    # Compare at output times common to both solutions, so no interpolation error is included
    _, i_f, i_r = np.intersect1d(np.round(fast['t'], 9), np.round(ref['t'], 9), return_indices=True)
    worst = 0.0
    for s in ('A', 'A_salt', 'B', 'C_salt', 'NaOEt', 'EtOH', 'NaCl', 'NMP'):
        worst = max(worst, float(np.max(np.abs(fast['species'][s][i_f, 0] - ref[s][i_r]))))
    # Check whether both methods predict the same time for residual A and A-salt to reach 1%
    ipc_ref = 100 * (ref['A'] + ref['A_salt']) / M.N_A0
    t_ref = M.first_crossing(ref['t'], ipc_ref[:, None], 1.0, after=recipe.feed_min)[0]
    t_fast = M.first_crossing(fast['t'], M.ipc_percent(fast), 1.0, after=recipe.feed_min)[0]
    return worst, abs(t_ref - t_fast), ref


# The solver comparison is repeated using the energy balance, including a simulated cooling failure
# This checks that both solvers predict the same temperature changes when cooling is lost,
# rather than only agreeing on species amounts during temperature-controlled operation
# The energy residual also checks that heat being generated, removed and added is also accounted for
def _compare_energy(recipe, p, settings, failure):
    """Largest temperature difference between the two solvers, and the energy balance residual."""
    batch = M.Batch(params=p[None, :], equivalents=np.array([recipe.equivalents]),
                    T_set=np.array([recipe.T_C]), T0=np.array([recipe.T_C]), feed_min=recipe.feed_min)
    fast = M.simulate(batch, 900.0, settings, mode='energy', failure_min=failure)
    ref = M.reference_solve(recipe, p, settings, t_end=900.0, energy=True, failure_min=failure)
    _, i_f, i_r = np.intersect1d(np.round(fast['t'], 9), np.round(ref['t'], 9), return_indices=True)
    dT = float(np.max(np.abs(fast['T'][i_f, 0] - ref['T'][i_r])))
    # Energy balance on the reference solution: d(m cp T) = Q_rxn - Q_cool + Q_stir + cp T_feed dm
    cp = settings.cp_kJ_kg_K
    m0 = ref['mass'][0]
    resid = (ref['mass'] * cp * ref['T'] - m0 * cp * ref['T'][0]
             - (ref['Q_rxn'] - ref['Q_cool'] + ref['Q_stir'] + cp * recipe.feed_T_C * (ref['mass'] - m0)))
    return dT, float(np.max(np.abs(resid)))


# Run all verification checks and stop if any calculated error exceeds its allowed tolerance
# The results are collected for the final verification report
def run(recipe, settings=M.Settings()):
    checks = {}
    # Test 1: Check that the molecular weights and reaction stoichiometry conserve total mass
    # This is performed through finding incorrect reaction equations or molecular weights that would create or lose mass
    mw = np.array([M.MW[s] for s in M.SPECIES])
    checks['stoichiometric_mass_residual_g_mol'] = float(np.max(np.abs(mw @ M.STOICH)))
    assert checks['stoichiometric_mass_residual_g_mol'] < 1e-9

    # Test 2: Compare the fast batch solver against the independent reference solver
    # This checks the predicted species amounts, IPC timing and cooling-failure temperature for both the standard recipe and 
    # changed parameters, so agreement is not accidental
    # Use a fixed random seed so the perturbed test cases are reproducible
    rng = np.random.default_rng(42)
    cases = [(recipe, M.BASE)]
    # Three additional batches are tested that have altered kinetic parameters and operating conditions
    for i in range(3):
        p = M.BASE * M.lognormal_factors(rng.standard_normal(10), 0.15)
        cases.append((replace(recipe, T_C=recipe.T_C + rng.normal(0, 2),
                              equivalents=recipe.equivalents * (1 + 0.02 * rng.normal())), p))
    # The largest error is kept across all test cases, rather than just checking one batch
    worst_n, worst_t, worst_T, worst_E = 0.0, 0.0, 0.0, 0.0
    for r, p in cases:
        dn, dt, ref = _compare_normal(r, p, settings)
        worst_n, worst_t = max(worst_n, dn), max(worst_t, dt)
        dT, dE = _compare_energy(r, p, settings, r.feed_min / 2)
        worst_T, worst_E = max(worst_T, dT), max(worst_E, dE)
    checks['fast_vs_reference_max_species_error_mol'] = worst_n
    checks['fast_vs_reference_max_IPC_time_error_min'] = worst_t
    checks['fast_vs_reference_max_failure_T_error_C'] = worst_T
    checks['reference_energy_balance_max_residual_kJ'] = worst_E
    assert worst_n < 2e-3 and worst_t < 0.1 and worst_T < 0.02 and worst_E < 1e-2

    # Test 3: Check element and total mass balances on the reference solution.
    # This tests whether sodium, chlorine and the organic material are conserved while
    # the reactor gains mass from the feed, helping detect errors in the reaction equations
    _, _, ref = _compare_normal(recipe, M.BASE, settings)
    fed = np.clip(ref['t'], 0, recipe.feed_min) / recipe.feed_min
    na = ref['A_salt'] + ref['C_salt'] + ref['NaOEt'] + ref['NaCl'] - M.N_A0 * recipe.equivalents * fed
    cl = ref['A'] + ref['A_salt'] + ref['NaCl'] - M.N_A0
    org = ref['A'] + ref['A_salt'] + ref['B'] + ref['C_salt'] - M.N_A0
    mass = ref['mass'] - M.M0_KG - M.feed_mass_kg(recipe.equivalents) * fed
    checks['reference_sodium_balance_mol'] = float(np.max(np.abs(na)))
    checks['reference_chlorine_balance_mol'] = float(np.max(np.abs(cl)))
    checks['reference_organic_balance_mol'] = float(np.max(np.abs(org)))
    checks['reference_total_mass_balance_kg'] = float(np.max(np.abs(mass)))
    assert max(checks['reference_sodium_balance_mol'], checks['reference_chlorine_balance_mol'],
               checks['reference_organic_balance_mol']) < 1e-6 and checks['reference_total_mass_balance_kg'] < 1e-8

    # Test 4a: Compare an adiabatic run with the exact temperature rise at complete conversion
    # With cooling and side reactions removed, the expected final temperature can be calculated
    # from the reaction heat. This checks the reaction-heat term in the energy balance
    p = M.BASE.copy()
    p[2] = 0.0                                                   # k3 = 0, so no impurity forms
    s0 = replace(settings, ua_scale=0.0, agitator_W=0.0)
    T0 = 20.0
    batch = M.Batch(params=p[None, :], equivalents=np.array([1.05]), T_set=np.array([T0]),
                    T0=np.array([T0]), feed_min=240.0, feed_T_C=T0)
    res = M.simulate(batch, 3000.0, s0, mode='energy')
    m_end = M.M0_KG + M.feed_mass_kg(1.05)
    # Predicted final temperature is compared with the heat released, divided by
    # the total heat capacity, when there is no cooling or side reaction
    T_exact = T0 + M.N_A0 * (p[7] + p[8]) / (m_end * settings.cp_kJ_kg_K)
    checks['adiabatic_rise_error_C'] = float(abs(res['T'][-1, 0] - T_exact))
    checks['adiabatic_final_T_C'] = float(res['T'][-1, 0])
    assert checks['adiabatic_rise_error_C'] < 1e-3

    # Test 4b: Compare the analytical pre-feed cooling time with direct numerical integration
    # This checks that the cooling-time calculation used in the operating schedule is correct
    # Check the calculated time to cool the initial charge against direct numerical integration
    t_an = E.prefeed_cooling_min(recipe.T_C, 25.0, settings)
    m = M.M0_KG
    G = float(M.conductance_W_K(m / settings.rho_kg_L, settings))
    f = lambda T, t: [(-G * (T[0] - settings.coolant_C) + settings.agitator_W) * 60 / (m * settings.cp_kJ_kg_K * 1000)]
    tt = np.linspace(0, 2 * max(t_an, 1), 20001)
    TT = odeint(f, [25.0], tt, rtol=1e-12, atol=1e-12)[:, 0]
    t_num = float(np.interp(-recipe.T_C, -TT, tt)) if recipe.T_C < 25 else 0.0
    checks['prefeed_cooling_analytical_min'] = t_an
    checks['prefeed_cooling_numerical_error_min'] = abs(t_num - t_an)
    assert checks['prefeed_cooling_numerical_error_min'] < 1e-3

    # Test 5: Check that the remaining A plus A-salt never increases during the batch
    # The reaction equations predict that this combined amount can only decrease as B forms;
    # an increase would suggest an error in the reaction equations or numerical solution
    batch = S.make_batch(recipe)
    res = M.simulate(batch, 1500.0, settings)
    checks['IPC_analyte_max_increase_percent'] = float(np.max(np.diff(M.ipc_percent(res)[:, 0])))
    assert checks['IPC_analyte_max_increase_percent'] < 1e-6

    # Test 6: Check the effect of tightening the numerical solver tolerances
    # If IPC timing, impurity timing and cooling margins barely change, the normal
    # tolerance settings are accurate enough for the reported results
    # Run the same 200 cases at normal and tighter solver tolerances to check
    # that the numerical settings do not materially affect the results
    d = S.Draws(200, 7)
    a = S.normal_metrics(recipe, S.make_batch(recipe, d), settings, t_end=1500)
    b = S.normal_metrics(recipe, S.make_batch(recipe, d), replace(settings, rtol=1e-8, atol=1e-9), t_end=1500)
    fin = np.isfinite(a['t_imp']) & np.isfinite(b['t_imp'])
    checks['tolerance_change_IPC_time_min'] = float(np.max(np.abs(a['t_ipc'] - b['t_ipc'])))
    checks['tolerance_change_impurity_time_min'] = float(np.max(np.abs(a['t_imp'][fin] - b['t_imp'][fin])))
    checks['tolerance_change_cooling_margin_kW'] = float(np.max(np.abs(a['cooling_margin_kW'] - b['cooling_margin_kW'])))
    assert checks['tolerance_change_IPC_time_min'] < 0.05 and checks['tolerance_change_impurity_time_min'] < 0.5
    checks.update(exact_solution_tests(settings))
    checks['all_passed'] = True
    return checks


def exact_solution_tests(settings=M.Settings()):
    """Black-box tests of the batch solver against analytical solutions (Tutorial 3, slide 3)."""
    checks = {}
    T25 = np.array([25.0])

    # First order: ring closure only, starting from 100 mol of salt. S(t) = 100 exp(-k2 t)
    p = M.BASE.copy()
    p[0] = p[2] = 0.0
    batch = M.Batch(params=p[None, :], equivalents=np.array([1.0]), T_set=T25, T0=T25, feed_min=1e-3)
    res = M.simulate(batch, 10.0, settings, y_init=np.array([[0.0, M.N_A0, 0.0]]))
    exact = M.N_A0 * np.exp(-p[1] * res['t'])
    checks['first_order_max_error_mol'] = float(np.max(np.abs(res['S'][:, 0] - exact)))
    assert checks['first_order_max_error_mol'] < 1e-3

    # Second order: deprotonation only, irreversible, equimolar A and NaOEt at constant volume
    # after a near-instantaneous feed. A(t) = A0 / (1 + k1 A0 (t - t0) / V)
    p = M.BASE.copy()
    p[1] = p[2] = 0.0
    p[6] = 1e12                                   # Keq so large that the reverse reaction is negligible
    batch = M.Batch(params=p[None, :], equivalents=np.array([1.0]), T_set=T25, T0=T25, feed_min=1e-4)
    res = M.simulate(batch, 30.0, settings)
    t, A = res['t'], res['A'][:, 0]
    V = res['volume'][-1, 0]
    sel = t >= 1.0
    t0, A0 = t[sel][0], A[sel][0]
    exact = A0 / (1 + p[0] * A0 * (t[sel] - t0) / V)
    checks['second_order_max_error_mol'] = float(np.max(np.abs(A[sel] - exact)))
    assert checks['second_order_max_error_mol'] < 1e-3

    # This checks that the forward and reverse reaction rates give the specified equilibrium constant,
    # rather than settling at the wrong composition. At long times
    # [A_salt][EtOH] / ([A][NaOEt]) must equal Keq (the volumes cancel)
    p = M.BASE.copy()
    p[1] = p[2] = 0.0
    batch = M.Batch(params=p[None, :], equivalents=np.array([1.0]), T_set=T25, T0=T25, feed_min=1e-4)
    res = M.simulate(batch, 60.0, settings)
    sp = {k: v[-1, 0] for k, v in res['species'].items()}
    K_model = sp['A_salt'] * sp['EtOH'] / (sp['A'] * sp['NaOEt'])
    checks['equilibrium_constant_reproduced'] = float(K_model)
    assert abs(K_model / p[6] - 1) < 1e-4

    # Pure-water pH, using H2O <=> H+ + OH-, Kw = 1.0e-14 mol2/L2 at 25 degC [R6],
    # The known pH of 7 provides an additional independent check of the BDF integrator
    # For a fast equilibrium problem; it does not validate the reactor chemistry
    # Recombination rate constant 1.4e11 L/(mol s) [R28]. Scaled variable x = [H+] / 1e-7.
    kb, Kw = 1.4e11, 1.0e-14
    scale = np.sqrt(Kw)
    # Use the BDF method for a simple water dissociation test with a known pH of 7 at 25 C
    sol = solve_ivp(lambda t, x: kb * scale * (1 - x * x), (0.0, 1e-3), [0.0], method='BDF',
                    rtol=settings.rtol, atol=1e-10, jac=lambda t, x: [[-2 * kb * scale * x[0]]])
    pH = -np.log10(sol.y[0, -1] * scale)
    checks['water_pH'] = float(pH)
    # A failed assertion indicates that the numerical result is outside the allowed error
    assert abs(pH - 7.0) < 1e-4
    return checks
