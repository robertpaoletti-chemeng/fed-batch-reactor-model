
"""AE630 fed-batch reactor model for the Group 6 project (CHEN30010, Autumn 2026).

Reaction scheme (Team 6 brief, p. 1; kinetic data from the table on p. 4):

    R1  A + NaOEt  <=>  A_salt + EtOH     r1 = k1f[A][NaOEt] - k1r[A_salt][EtOH]
    R2  A_salt      ->  B + NaCl          r2 = k2[A_salt]
    R3  B + NaOEt   ->  C_salt            r3 = k3[B][NaOEt]

where k1r = k1f / Keq.

References in square brackets, e.g. [R1], are listed in REFERENCES.md.

Units: mol, L, kg, min, degC and kJ throughout. Powers given in W are converted to kJ/min
with the factor 0.06.

The module is organised in three parts:
  1. Constants and the material basis (solvent, molecular weights, Dynochem heat-transfer data).
  2. A batch solver that integrates many simulations together (Monte Carlo draws or scan
     conditions) using an implicit BDF method with an analytical sparse Jacobian.
  3. A simple reference solver that tracks all eight species with odeint. It is used only in
     verification.py to check the batch solver.
"""

# Import the libraries required for numerical calculations, ODE integration,
# parameter storage and handling numerical warnings.
from dataclasses import dataclass, field, replace
import math
import warnings

import numpy as np
from scipy.integrate import solve_ivp, odeint
from scipy import sparse

# ---------------------------------------------------------------------------
# 1. Constants and material basis

# Universal gas constant and reference temperature used in the Arrhenius
# equations to calculate temperature-dependent reaction rate constants.
R_GAS = 8.314462618          # J/(mol K)
T_REF_K = 298.15             # reference temperature for the kinetic data (25 degC)

# Molecular weights in g/mol. MW(A) = 220 is given in the brief [R1];
# atomic weights from [R6].
# Molecular weights of the other reacting species are calculated from
# their chemical composition and the reaction stoichiometry.
# B is A less HCl, since ring closure releases NaCl from the salt.
# These values ensure that each reaction satisfies mass conservation.
H, NA, CL = 1.00794, 22.98977, 35.453
MW_ETOH = 46.06844

MW = {
    'A': 220.0,
    'A_salt': 220.0 + NA - H,
    'B': 220.0 - H - CL,
    'C_salt': 220.0 - H - CL + MW_ETOH + NA - H,   # B + NaOEt
    'NaOEt': MW_ETOH + NA - H,
    'EtOH': MW_ETOH,
    'NaCl': NA + CL,
    'NMP': 99.13,
}

# Species names are stored in a fixed order for the numerical calculations.
SPECIES = list(MW)

# Stoichiometric matrix is created where the rows follow "SPECIES", columns are R1, R2 and R3.
# Negative coefficients represent reactants consumed and positive coefficients are products formed.
# Zero coefficients indicate no participation in the reaction.
# This matrix is also used to verify conservation of mass in each reaction.
STOICH = np.array([[-1, 0, 0], [1, -1, 0], [0, 1, -1], [0, 0, 1],
                   [-1, 0, -1], [1, 0, 0], [0, 1, 0], [0, 0, 0]], float)

# Kinetic and thermal parameters provided in the brief [R1].
# k1f, k2 and k3 are the reaction rate constants at 25 degC.
# Ea1, Ea2 and Ea3 are the activation energies used in the Arrhenius equation.
# Keq25 is the equilibrium constant for reversible reaction R1 at 25 degC.
# dH1, dH2 and dH3 represent the heat released by each reaction.
# k2 = 0.0206 1/s is converted to 1.236 1/min for unit consistency.
PARAMETER_NAMES = ('k1f25', 'k225', 'k325', 'Ea1_J', 'Ea2_J', 'Ea3_J',
                   'Keq25', 'dH1_kJ', 'dH2_kJ', 'dH3_kJ')

# Store the nominal parameter values in the same order as PARAMETER_NAMES.
# Reaction enthalpies are stored as positive heats released because all
# three reactions are exothermic. These are used in the energy balance.
BASE = np.array([173.3, 0.0206 * 60, 0.0039, 32600., 93000., 87900., 22., 51., 132., 86.])

# Solvent is 60/40 vol% NMP/ethanol at 25 degC (technical note 2 [R1]).
# The solvent masses are calculated from the volume fractions and densities.
# The mass basis matches the Dynochem calculations [R2] (930.04 kg/m3,
# Cp 1.89717 kJ/kg K) so that the heat-transfer calculations are consistent.
NMP_KG_PER_L_SOLVENT = 307.84 / 500      # NMP mass per litre of solvent (1.026 kg/L x 0.6) [R4, R29]
ETOH_KG_PER_L_SOLVENT = 157.18 / 500     # ethanol mass per litre of solvent (0.786 kg/L x 0.4) [R3]

# Assume constant solution density using additive volumes.
# The specific heat capacity is calculated as a mass-weighted average
# of NMP and ethanol. Both properties are used in the energy balance.
RHO_KG_L = 465.02 / 500                  # solution density (kg/L), additive volumes, taken as constant [R17]
CP_KJ_KG_K = (307.84 * 1.62 + 157.18 * 2.44) / 465.02   # mass-weighted solvent Cp, 1.89717 kJ/kg K [R2, R3, R4, R17]

# Initial material basis from technical note 5 of the project brief.
# The reactor initially contains 100 mol of A in 400 L of solvent.
# NaOEt is subsequently introduced in 100 L of solvent during the feed.
V_SOLVENT_REACTOR_L = 400.0              # technical note 5
V_SOLVENT_FEED_L = 100.0
N_A0 = 100.0                             # mol of Intermediate A per batch (technical note 5)

# AE630 glass-lined vessel (Dynochem template ID 3889) [R2].
# UA represents the overall heat-transfer coefficient multiplied by area.
# Dynochem provides UA at the initial and final liquid volumes.
# The model interpolates between these values as the reactor fills.
# Values come from Dynochem 2.1.1 at 91 rpm and 21 degC,
# with SYLTHERM XLT (coolant) entering at 15 degC and 4 kg/s.
UA_ANCHORS = ((423.6549, 495.854), (531.3377, 589.372))  # (volume L, UA W/K) at initial and final fill

# Agitator power is included as a heat input to the reactor.
# Coolant heat-capacity flow rate is calculated as mass flow rate
# multiplied by specific heat capacity, and is used to model cooling.
AGITATOR_W = 142.96                      # agitator power, assumed to be dissipated entirely as heat
COOLANT_CAPACITY_W_K = 4.0 * 1750.0      # Cp of SYLTHERM XLT at 15 degC [R5]
COOLANT_INLET_C = 15.0                   # jacket inlet temperature (brief item 8 [R1], Dynochem basis)

# Operating and product-quality limits specified in the project brief.
# The reactor temperature must remain below 35 degC.
# At IPC (In-Process Control), residual A (including A-salt) must be <= 1% of initial A.
# The impurity C to product B molar ratio must be <= 1.75%.
T_LIMIT_C = 35.0
IPC_LIMIT_PERCENT = 1.0                  # A + A-salt remaining, % of the A charged
IMPURITY_LIMIT_PERCENT = 1.75            # C : B, mol %


# Operating conditions are stored as a recipe so they can be reused
# or varied in the sensitivity and uncertainty studies.
# The "recipe" is the operating conditions that define how the reaction is carried out.
# frozen=True prevents accidental changes to an existing recipe.
@dataclass(frozen=True)
class Recipe:
    """Operating recipe. All times are measured from the start of the NaOEt feed.

    The defaults are the recipe selected by run_all.py. The studies build other recipes from
    this class as required.
    """

    # Selected operating conditions from the recipe optimisation.
    # NaOEt equivalents are the amounts of sodium ethoxide (NaOEt) added relative 
    # to the initial amount of reactant A, expressed as a molar ratio.
    # Sampling takes place after the feed, which allows for additional reaction time.
    T_C: float = 22.0                 # reaction temperature set-point during the feed and hold
    equivalents: float = 1.05         # mol NaOEt fed per mol A
    feed_min: float = 300.0           # duration of the constant-rate feed
    sample_min: float = 430.0         # IPC sample time
    feed_T_C: float = 25.0            # feed temperature (solvent specified at 25 degC)

    # Additional time is allowed for QC analysis and subsequent quenching.
    # These delays are included because the reaction can continue while
    # awaiting the QC result, potentially increasing impurity formation.
    qc_turnaround_min: float = 105.0  # 60 min HPLC (brief minimum) plus transport, queue and review
    quench_min: float = 30.0          # time from QC result to neutralisation of the base

    # Calculate when the IPC result becomes available after sampling.
    @property
    def qc_result_min(self):
        return self.sample_min + self.qc_turnaround_min

    # Calculate when quenching is completed after the QC result becomes available.
    # This is treated as the end of the reaction, when the final impurity
    # specification is assessed
    @property
    def quench_complete_min(self):
        """End of reaction, at which the C : B specification is assessed."""
        return self.qc_result_min + self.quench_min


# Store the physical properties, cooling conditions and numerical solver
# settings separately from the operating recipe.
# This allows different model assumptions to be tested without changing
# the underlying reaction equations.
@dataclass(frozen=True)
class Settings:
    # The equilibrium constant can either vary with temperature using
    # the van't Hoff equation or remain constant at its reference value.
    equilibrium: str = 'vanthoff'     # 'vanthoff' (Keq depends on T) or 'constant' (Keq = 22)

    # Physical properties and heat-transfer parameters used in the
    # reactor energy balance. ua_scale allows heat-transfer performance
    # to be varied during sensitivity and uncertainty studies.
    rho_kg_L: float = RHO_KG_L
    cp_kJ_kg_K: float = CP_KJ_KG_K
    ua_scale: float = 1.0
    coolant_C: float = COOLANT_INLET_C
    coolant_capacity_W_K: float = COOLANT_CAPACITY_W_K
    agitator_W: float = AGITATOR_W

    # Numerical solver tolerances control the acceptable integration error.
    # Smaller tolerances generally improve accuracy but increase computation time.
    # max_step_min limits the maximum time step taken by the solver.
    rtol: float = 1e-6     # tolerance checked against tighter runs in verification.py
    atol: float = 1e-7
    max_step_min: float = 30.0   # upper limit on the integrator step, which keeps trial steps well behaved


# ---------------------------------------------------------------------------
# Material inventories

# Calculate the initial moles of each species in the reactor before feeding.
# The reactor initially contains 100 mol of A and 400 L of NMP/ethanol solvent.
# A further 100 L of solvent containing NaOEt is added during the feeding stage
# Solvent masses are converted into moles using their molecular weights.
def initial_charge():
    """Moles in the reactor before the feed starts: 100 mol A in 400 L of solvent."""
    n = dict.fromkeys(SPECIES, 0.0)
    n['A'] = N_A0
    n['EtOH'] = V_SOLVENT_REACTOR_L * ETOH_KG_PER_L_SOLVENT * 1000 / MW['EtOH']
    n['NMP'] = V_SOLVENT_REACTOR_L * NMP_KG_PER_L_SOLVENT * 1000 / MW['NMP']
    return n

# Calculate the moles of each species in the feed vessel.
# The NaOEt quantity depends on the selected equivalents relative to A.
# The feed also contains 100 L of the same NMP/ethanol solvent mixture.
def feed_charge(equivalents):
    """Moles in the feed vessel: NaOEt dissolved in 100 L of the same solvent (technical note 3)."""
    n = dict.fromkeys(SPECIES, 0.0)
    n['NaOEt'] = N_A0 * equivalents
    n['EtOH'] = V_SOLVENT_FEED_L * ETOH_KG_PER_L_SOLVENT * 1000 / MW['EtOH']
    n['NMP'] = V_SOLVENT_FEED_L * NMP_KG_PER_L_SOLVENT * 1000 / MW['NMP']
    return n


# Calculate total mass by multiplying the moles of each species by its
# molecular weight, summing the results and converting grams to kilograms.
def mass_kg(n):
    return sum(n[s] * MW[s] for s in SPECIES) / 1000


# Calculate the initial reactor mass and solvent inventories.
# These values are reused throughout the model to calculate changing
# reactor mass, volume and species concentrations during feeding.
M0_KG = mass_kg(initial_charge())                 # 394.016 kg, i.e. 423.65 L (Dynochem initial fill)
ETOH0 = initial_charge()['EtOH']
ETOH_FEED = feed_charge(1.0)['EtOH']
NMP0 = initial_charge()['NMP']
NMP_FEED = feed_charge(1.0)['NMP']


# Calculate the total feed mass for a specified NaOEt equivalent.
# Used to find the increase in the reactor mass during feeding.
def feed_mass_kg(equivalents):
    return mass_kg(feed_charge(equivalents))


# Calculate the overall heat-transfer conductance (UA) at a given reactor volume.
# Dynochem provides UA values at the initial and final reactor fill levels.
# Linear interpolation estimates UA at intermediate volumes as the reactor fills.
# ua_scale can be adjusted to investigate uncertainty in heat-transfer performance.
def ua_W_K(volume_L, ua_scale=1.0):
    """UA by linear interpolation between the Dynochem values at the initial and final fill."""
    (v1, u1), (v2, u2) = UA_ANCHORS
    return ua_scale * (u1 + (u2 - u1) * (np.asarray(volume_L) - v1) / (v2 - v1))


# The effective heat-transfer conductance between the reactor and cooling jacket is calculated 
# accounting for the coolant warming as it flows.
# The resulting conductance G is used to calculate cooling duty:
# Q = G(T_reactor - T_coolant,inlet).
def conductance_W_K(volume_L, settings):
    """Effective conductance referred to the jacket inlet temperature.

    The coolant warms as it passes through the jacket, so the heat removed is
    G (T - T_inlet) with G = Cj (1 - exp(-UA/Cj)).
    """
    ua = ua_W_K(volume_L, settings.ua_scale)
    cj = settings.coolant_capacity_W_K       # Cj is the coolant heat-capacity flow rate (mass flow rate x Cp)
    return cj * (-np.expm1(-ua / cj))


# Generate lognormal multipliers for the uncertainty analysis.
# z represents standard-normal random values and cv is the coefficient
# of variation (standard deviation divided by the mean).
# The lognormal distribution ensures uncertain parameters remain positive.
# The correction term gives the multipliers a mean of approximately 1.
def lognormal_factors(z, cv):
    """Lognormal multipliers with mean 1 and relative standard deviation cv.

    A lognormal distribution keeps rate constants and activation energies positive.
    """
    s = np.sqrt(np.log1p(cv * cv))
    return np.exp(s * z - 0.5 * s * s)


# ---------------------------------------------------------------------------
# 2. Batch solver

# First step is to define the inputs required to simulate multiple reactor batches together.
# This allows the operating conditions or Monte Carlo samples to be solved
# in a single numerical integration

# Instead of integrating all eight species independently, the model
# integrates A, A_salt and C_salt, with temperature added when required.
# The remaining species are calculated using stoichiometric material balances.
@dataclass
class Batch:
    """N independent simulations that share the same feed time.

    All arrays have length N. Only three amounts per simulation are integrated, (A, A_salt, C),
    plus temperature when the energy balance is solved. The remaining species follow from the
    material balances:

        B     = 100 - A - A_salt - C              (organic balance)
        NaOEt = NaOEt fed(t) - (100 - A) - C      (net extent of R1 is 100 - A; extent of R3 is C)
        EtOH  = EtOH0 + EtOH fed(t) + (100 - A)
        NaCl  = B + C,   NMP = NMP0 + NMP fed(t)
    """

    # Arrays contain the kinetic parameters, NaOEt equivalents and
    # temperatures for each independent simulation.
    params: np.ndarray                 # (N, 10) kinetic and thermal parameters
    equivalents: np.ndarray            # (N,) NaOEt equivalents actually fed
    T_set: np.ndarray                  # (N,) controlled temperature in normal operation
    T0: np.ndarray                     # (N,) initial temperature for energy-balance runs
    feed_min: float
    feed_T_C: float = 25.0
    feed_stop_min: float = None        # time at which the feed is stopped early, if any

    # Determine the number of simulations from the number of NaOEt
    # equivalent values provided.
    @property
    def n(self):
        return len(self.equivalents)

    # Determine the actual feed end time.
    # Normally the feed finishes after feed_min, but it can be stopped
    # earlier to simulate an interrupted feed or emergency shutdown.
    @property
    def feed_end(self):
        return self.feed_min if self.feed_stop_min is None else min(self.feed_min, self.feed_stop_min)

    # Calculate the fraction of the total feed delivered at time t.
    # A constant feed rate is assumed, so the fraction increases linearly
    # with time until feeding stops.
    # np.clip prevents the fraction becoming negative or exceeding the
    # fraction delivered at the actual feed end time.
    def fed_fraction(self, t):
        """Fraction of the feed delivered by time t."""
        return np.clip(t, 0, self.feed_end) / self.feed_min

    # Calculate reactor mass as the initial charge plus the mass of feed
    # added up to time t. This accounts for increasing reactor inventory.
    def mass(self, t):
        """Liquid mass in the reactor (kg) at time t."""
        return M0_KG + feed_mass_kg(self.equivalents) * self.fed_fraction(t)

    # Calculate the constant feed mass flow rate while feeding is active.
    # The feed rate becomes zero once the feed has stopped.
    def feed_mass_rate(self, t):
        return feed_mass_kg(self.equivalents) / self.feed_min if t < self.feed_end else 0.0 * self.equivalents


# Calculate temperature-dependent reaction rate constants using
# the Arrhenius equation, referenced to the kinetic data at 25 degC.
# Also calculate the temperature dependence of the equilibrium constant
# for reversible reaction R1.
def _kinetics(p, Tc, convention):
    """Rate constants at temperature Tc and their temperature sensitivities, d(ln k)/dT."""

    # Convert temperature to Kelvin and calculate the common Arrhenius term.
    # The parameter array p contains the rate constants, activation energies,
    # equilibrium constant and reaction enthalpies.
    Tk = Tc + 273.15
    f = (1 / T_REF_K - 1 / Tk) / R_GAS

    # Apply the Arrhenius equation to reactions R1, R2 and R3:
    # k(T) = k_ref * exp[(Ea/R)(1/T_ref - 1/T)].
    # Reaction rates increase with temperature for positive activation energies.
    k1 = p[:, 0] * np.exp(p[:, 3] * f)
    k2 = p[:, 1] * np.exp(p[:, 4] * f)
    k3 = p[:, 2] * np.exp(p[:, 5] * f)

    # The van't Hoff option accounts for the temperature dependence of Keq.
    # Since R1 is exothermic, increasing temperature decreases its
    # equilibrium constant, favouring the reverse reaction.
    if convention == 'vanthoff':
        # van't Hoff equation with dH1 = -51 kJ/mol [R21]: Keq decreases as temperature increases
        K = p[:, 6] * np.exp(-p[:, 7] * 1000 * f)
        a_rev = p[:, 3] + p[:, 7] * 1000           # activation energy of the reverse reaction

    # Alternatively, Keq can be held constant at its reference value.
    # This option allows comparison with the temperature-dependent model.
    elif convention == 'constant':
        K = p[:, 6] * np.ones_like(Tk)
        a_rev = p[:, 3]
    else:
        raise ValueError('equilibrium must be "vanthoff" or "constant"')

    # Calculate the reverse rate constant from the forward rate
    # constant and equilibrium constant: Keq = k_forward / k_reverse.
    kr = k1 / K

    # Calculate the temperature sensitivities d(ln k)/dT.
    # These derivatives are needed to construct the analytical Jacobian
    # used by the ODE solver (solve_ivp using the BDF method).
    inv = 1 / (R_GAS * Tk * Tk)
    return k1, kr, k2, k3, p[:, 3] * inv, a_rev * inv, p[:, 4] * inv, p[:, 5] * inv


# Reconstruct the amounts of all eight chemical species using the
# three independently integrated quantities: A, A_salt and C_salt.
# This reduces the number of differential equations required and
# ensures that the species satisfy the stoichiometric material balances.
def species_from_reduced(A, S, C, t, batch):
    """Amounts of all eight species (mol) reconstructed from A, A_salt and C."""

    # Convert time into an array and calculate the fraction of feed added.
    # Reshape the feed fraction when multiple time points are provided
    # so it can be combined with the simulation arrays.
    t = np.asarray(t, float)
    frac = batch.fed_fraction(t)
    if frac.ndim:                        # arrays are laid out as (time, simulation)
        frac = frac[:, None]

    # Organic material balance: the initial 100 mol of A is distributed
    # between unreacted A, A_salt, desired product B and impurity C_salt.
    B = N_A0 - A - S - C

    # NaOEt balance: the amount remaining equals the amount fed minus
    # the net amount consumed by reactions R1 and R3.
    E = N_A0 * batch.equivalents * frac - (N_A0 - A) - C

    # Ethanol balance: initial ethanol plus ethanol introduced in the feed,
    # together with ethanol produced by the net forward reaction R1.
    Et = ETOH0 + ETOH_FEED * frac + (N_A0 - A)

    # NaCl formation follows reaction R2, while NMP is treated as an
    # inert solvent whose amount increases only through feeding.
    return dict(A=A, A_salt=S, B=B, C_salt=C, NaOEt=E, EtOH=Et, NaCl=B + C,
                NMP=NMP0 + NMP_FEED * frac + 0 * A)


# Store previously calculated kinetic constants to avoid unnecessary
# repeated calculations when temperature and parameters are unchanged.
_KINETICS_CACHE = {}


# Reuse the previous kinetic calculation if the parameter array,
# temperature and equilibrium convention are identical.
# This improves computational efficiency, particularly during
# temperature-controlled simulations with many Monte Carlo samples.
def _cached_kinetics(p, Tc, convention):
    """_kinetics() with the last result kept. In controlled operation the temperature is constant
    for long periods, so the rate constants do not need to be recomputed at every solver step."""
    last = _KINETICS_CACHE.get('last')
    if last is not None and last[0] is p and last[1] == convention and np.array_equal(last[2], Tc):
        return last[3]
    out = _kinetics(p, Tc, convention)
    _KINETICS_CACHE['last'] = (p, convention, np.array(Tc, copy=True), out)
    return out


# Calculate the reaction rates and their derivatives for the ODE solver.
# The reaction rates are expressed in mol/min, allowing the model to
# calculate how the amounts of each species change with time.
def _rates(x, t, Tc, batch, settings):
    """Net reaction rates n1, n2, n3 in mol/min, with their partial derivatives."""

    # Extract the three independently integrated species amounts.
    A, S, C = x

    # Calculate the feed fraction and reactor volume at the current time.
    # Reactor volume is obtained from mass and the assumed constant density.
    frac = batch.fed_fraction(t)
    V = batch.mass(t) / settings.rho_kg_L

    # Reconstruct the amounts of B, NaOEt and ethanol using material balances.
    B = N_A0 - A - S - C
    E = N_A0 * batch.equivalents * frac - (N_A0 - A) - C
    Et = ETOH0 + ETOH_FEED * frac + (N_A0 - A)

    # Obtain the temperature-dependent kinetic constants and their
    # derivatives from the cached kinetic calculation.
    k1, kr, k2, k3, d1, dr, d2, d3 = _cached_kinetics(batch.params, Tc, settings.equilibrium)

    # R1: reversible reaction between A and NaOEt to form A_salt.
    # The net rate equals the forward rate minus the reverse rate.
    # R2: first-order conversion of A_salt to desired product B.
    # R3: second-order reaction of B with NaOEt to form impurity C_salt.
    # Concentration-based rates are converted to mol/min using volume.
    n1 = (k1 * A * E - kr * S * Et) / V
    n2 = k2 * S
    n3 = k3 * B * E / V

    # Calculate partial derivatives of the reaction rates with respect
    # to A, A_salt and C_salt.
    # These derivatives describe how reaction rates respond to changes
    # in species amounts and form part of the analytical Jacobian.
    # Derivatives with respect to A, A_salt and C, using dE/dA = 1, dEt/dA = -1, dE/dC = -1
    # and dB/dA = dB/dS = dB/dC = -1
    dn1 = ((k1 * (E + A) + kr * S) / V, -kr * Et / V, -k1 * A / V)
    dn2 = (0 * A, k2, 0 * A)
    dn3 = (k3 * (B - E) / V, -k3 * E / V, -k3 * (E + B) / V)

    # Calculate the partial derivatives of each reaction rate with
    # respect to temperature using the Arrhenius sensitivities.
    # These are needed when solving the coupled mass and energy balances.
    dT = ((k1 * d1 * A * E - kr * dr * S * Et) / V, k2 * d2 * S, k3 * d3 * B * E / V)

    # Return reaction rates, species derivatives, temperature derivatives
    # and reactor volume for use in the differential equation solver.
    return (n1, n2, n3), (dn1, dn2, dn3), dT, V


# Assemble the analytical Jacobian matrices for all simulations into
# one sparse block-diagonal matrix.
# Each block represents an independent reactor simulation, so most
# entries in the combined matrix are zero.
# Sparse storage reduces memory use and speeds up the implicit BDF solver.
def _block_jac(blocks):
    """Assemble N small k x k Jacobian blocks into one block-diagonal sparse matrix."""
    N, k, _ = blocks.shape
    return sparse.bsr_matrix((blocks, np.arange(N), np.arange(N + 1)), shape=(N * k, N * k)).tocsc()


# This section sets up the equations that the ODE solver will solve.
# We can either hold the temperature at a set point or calculate how it changes.
def _rhs_factory(batch, settings, mode, cooling_on, feed_on, temperature_fn, hold_T=False):
    """Build the right-hand side and Jacobian for one integration segment.

    mode 'normal'  temperature follows temperature_fn(t), i.e. the controller holds the set-point.
    mode 'energy'  temperature is obtained from the liquid energy balance.
    hold_T         energy mode, but with temperature held constant (dT/dt = 0) until cooling
                   is lost. Used for the 'controlled until failure' case.
    """
    # Each simulation uses the same number of equations. The energy model
    # needs one extra equation because temperature is also being calculated.
    N = batch.n
    p = batch.params
    h = p[:, 7:10]
    k = 3 if mode == 'normal' else 4

 # The solver stores everything in one long array,
    def unpack(y):
        y = y.reshape(N, k)
        return y[:, 0], y[:, 1], y[:, 2], (y[:, 3] if k == 4 else None)

 # These are the actual differential equations for the reactor.
 # The reaction rates determine how quickly each species changes.
    def fun(t, y):
        A, S, C, T = unpack(y)
        Tc = temperature_fn(t) if T is None else T
        (n1, n2, n3), _, _, V = _rates((A, S, C), t, Tc, batch, settings)
        out = np.empty((N, k))
        # A is used up in R1, A-salt is formed in R1 and used in R2, and the unwanted C-salt is formed in R3.
        out[:, 0] = -n1
        out[:, 1] = n1 - n2
        out[:, 2] = n3
        # For the energy model, temperature change is also calculated.
        # Heat comes from the reactions and agitator, while the feed and
        # cooling jacket can add or remove heat depending on temperature.
        if k == 4:
            m = batch.mass(t)
            mdot = batch.feed_mass_rate(t) if feed_on else 0.0
            G = conductance_W_K(V, settings) * 0.06 if cooling_on else 0.0
            heat = h[:, 0] * n1 + h[:, 1] * n2 + h[:, 2] * n3
             # Multiply power in W by 0.06 to convert it to kJ/min.
             # Divide the net heat input by m*Cp to get dT/dt in degC/min.
             # m cp dT/dt = reaction heat + agitation + feed sensible heat - jacket duty [R21]
            out[:, 3] = (heat + settings.agitator_W * 0.06 + mdot * settings.cp_kJ_kg_K * (batch.feed_T_C - T)
                         - G * (T - settings.coolant_C)) / (m * settings.cp_kJ_kg_K)
            # In the controlled-until-failure case, temperature is fixed
            # until the cooling failure occurs
            if hold_T:
                out[:, 3] = 0.0
        return out.ravel()

    # The Jacobian shows how each differential equation changes when
    # the species amounts or temperature change slightly.
    # Supplying it directly helps the BDF solver run more efficiently.
    def jac(t, y):
        A, S, C, T = unpack(y)
        Tc = temperature_fn(t) if T is None else T
        _, (dn1, dn2, dn3), dT, V = _rates((A, S, C), t, Tc, batch, settings)
        J = np.zeros((N, k, k))
        for j in range(3):
            J[:, 0, j] = -dn1[j]
            J[:, 1, j] = dn1[j] - dn2[j]
            J[:, 2, j] = dn3[j]
        # If temperature is also being solved, include how reaction rates
        # depend on temperature and how heat release depends on species amounts.
        if k == 4:
            m = batch.mass(t)
            mcp = m * settings.cp_kJ_kg_K
            mdot = batch.feed_mass_rate(t) if feed_on else 0.0
            G = conductance_W_K(V, settings) * 0.06 if cooling_on else 0.0
            J[:, 0, 3] = -dT[0]
            J[:, 1, 3] = dT[0] - dT[1]
            J[:, 2, 3] = dT[2]
            for j in range(3):
                J[:, 3, j] = (h[:, 0] * dn1[j] + h[:, 1] * dn2[j] + h[:, 2] * dn3[j]) / mcp
            J[:, 3, 3] = (h[:, 0] * dT[0] + h[:, 1] * dT[1] + h[:, 2] * dT[2]
                          - mdot * settings.cp_kJ_kg_K - G) / mcp
            # If temperature is being held constant, its equation has no
            # change, so the corresponding Jacobian row is zero.
            if hold_T:
                J[:, 3, :] = 0.0
        return _block_jac(J)
    
    # Give the solver both the differential equations and their Jacobian.
    return fun, jac, k

# Set the times at which we want to save results.
# Use one-minute intervals initially, then two-minute intervals for
# longer runs. Also include important times such as feed stops or failures.
def time_grid(t_end, extra=()):
    """Output times: every minute up to 1200 min and every 2 min after that."""
    g = np.r_[np.arange(0, min(t_end, 1200) + 1e-9, 1.0),
              np.arange(1202, t_end + 1e-9, 2.0) if t_end > 1200 else []]
    return np.unique(np.r_[g, [t for t in extra if 0 <= t <= t_end], t_end])


# Solve one part of the batch using the implicit BDF method.
# If the solver encounters a numerical problem, retry with a smaller
# maximum time step rather than keeping unreliable results.
def _integrate(fun, jac, lo, hi, y0, t_eval, settings, atol):
    """Integrate one segment with the BDF method.

    If any invalid floating-point operation occurs inside the integrator (a trial step that
    overflows), the segment is integrated again with a smaller maximum step, so that no result
    from a disturbed step is ever used.
    """
    for max_step in (settings.max_step_min, 2.0, 0.5):
        with warnings.catch_warnings():
            warnings.simplefilter('error', RuntimeWarning)
             # Treat numerical overflow warnings as errors so we can retry.
            try:
                sol = solve_ivp(fun, (lo, hi), y0, method='BDF', jac=jac, t_eval=t_eval,
                                rtol=settings.rtol, atol=atol, first_step=1e-4, max_step=max_step)
            except (RuntimeWarning, FloatingPointError):
                continue
        # Only accept a solution if the solver succeeded and all values
        # are finite (not infinity or NaN).
        if sol.success and np.all(np.isfinite(sol.y)):
            return sol
    raise RuntimeError('Integration failed in segment %.1f-%.1f min' % (lo, hi))

# Run the reactor simulation from the start of feeding to the chosen end time.
# The same function is used for normal operation and cooling-failure cases.
def simulate(batch, t_end, settings=Settings(), mode='normal', failure_min=None,
             temperature_fn=None, extra_times=(), controlled_until_failure=False, y_init=None):
    """Integrate all simulations in a batch from the start of the feed to t_end.

    Parameters
    ----------
    mode : 'normal' uses the controlled temperature T_set, or temperature_fn(t) if supplied.
           'energy' solves the energy balance with the jacket inlet at settings.coolant_C.
    failure_min : time at which jacket cooling is lost (energy mode only). The feed and the
           agitator continue unless batch.feed_stop_min is set.
    controlled_until_failure : hold T at T0 until the failure instead of cooling with the
           15 degC jacket.
    y_init : optional (N, 3) array of initial A, A_salt and C. Used by the exact-solution tests
           in verification.py; normal runs start from 100 mol A.

    Returns a dict with the time grid t (M,), arrays A, S, C and T of shape (M, N), the full
    species amounts, and the liquid mass and volume.
    """
    # The temperature set point from the batch recipe is used.
    N = batch.n
    if temperature_fn is None:
        temperature_fn = lambda t: batch.T_set
    # Split the simulation wherever operating conditions change.
    # This avoids trying to integrate across a sudden feed stop or cooling failure.
    # Integrate in segments so that the end of the feed and the loss of cooling fall on a boundary
    breaks = sorted({0.0, t_end, *[b for b in (batch.feed_end, failure_min) if b is not None and 0 < b < t_end]})
    grid = time_grid(t_end, extra=tuple(extra_times) + tuple(breaks))
    # Set the starting amounts: 100 mol of A, with no A-salt or C-salt.
    # The verification tests can provide different starting values.
    k = 3 if mode == 'normal' else 4
    y = np.zeros((N, k))
    y[:, 0] = N_A0
    if y_init is not None:
        y[:, :3] = y_init
    if k == 4:
        y[:, 3] = batch.T0
    out_t, out_y = [], []
    for lo, hi in zip(breaks[:-1], breaks[1:]):
        feed_on = lo < batch.feed_end
        cooling_on = failure_min is None or lo < failure_min
        fun, jac, _ = _rhs_factory(batch, settings, 'normal' if k == 3 else 'energy',
                                   cooling_on, feed_on, temperature_fn,
                                   hold_T=controlled_until_failure and cooling_on and failure_min is not None)
        seg = grid[(grid >= lo) & (grid <= hi)]
        atol = np.tile([settings.atol] * 3 + ([1e-7] if k == 4 else []), N)
        sol = _integrate(fun, jac, lo, hi, y.ravel(), seg, settings, atol)
        ys = sol.y.T.reshape(len(sol.t), N, k)
        if out_t:                     # first point repeats the end of the previous segment
            ys, ts = ys[1:], sol.t[1:]
        else:
            ts = sol.t
        out_t.append(ts)
        out_y.append(ys)
        y = sol.y[:, -1].reshape(N, k)
    t = np.concatenate(out_t)
    Y = np.concatenate(out_y)
    res = dict(t=t, A=Y[:, :, 0], S=Y[:, :, 1], C=Y[:, :, 2])
    if k == 4:
        res['T'] = Y[:, :, 3]
    else:
        res['T'] = np.array([temperature_fn(ti) * np.ones(N) for ti in t])
    res['species'] = species_from_reduced(res['A'], res['S'], res['C'], t, batch)
    res['batch'] = batch
    res['mass'] = M0_KG + feed_mass_kg(batch.equivalents)[None, :] * batch.fed_fraction(t)[:, None]
    res['volume'] = res['mass'] / settings.rho_kg_L
    return res


# ---------------------------------------------------------------------------
# Post-processing

# Estimate a result at an exact time between two saved time points.
# This is useful when checking the sample or quench time.
def interp_at(res, key_values, time):
    """Linearly interpolate an (M, N) result array at a single time."""
    t = res['t']
    i = np.searchsorted(t, time)
    i = min(max(i, 1), len(t) - 1)
    w = (time - t[i - 1]) / (t[i] - t[i - 1])
    return key_values[i - 1] * (1 - w) + key_values[i] * w


# Find when a result first passes a chosen limit.
# e.g.: We can find when the remaining A falls below 1%.
def first_crossing(t, values, limit, after=0.0, direction='down'):
    """Time at which each column first reaches `limit`, searching from time `after`.

    direction='down' looks for values <= limit and 'up' for values >= limit. The crossing is
    interpolated linearly between output points; np.inf is returned if it never occurs.
    """
    # Search modified so that it starts from the requested time, 
    # rather than always from the start of the simulation.
    mask = t >= after
    tt, vv = t[mask], values[mask]
    # Check whether the values have crossed this limit in each simulation.
    hit = vv <= limit if direction == 'down' else vv >= limit
    has = hit.any(axis=0)
    i = hit.argmax(axis=0)
    cols = np.arange(vv.shape[1])
    # Use the points just before and after the crossing to estimate
    # a more accurate crossing time by linear interpolation.
    im1 = np.maximum(i - 1, 0)
    v0, v1 = vv[im1, cols], vv[i, cols]
    t0, t1 = tt[im1], tt[i]
    with np.errstate(divide='ignore', invalid='ignore'):
        tc = np.where(i == 0, tt[0], t0 + (limit - v0) * (t1 - t0) / (v1 - v0))
    return np.where(has, tc, np.inf)


# Work out the percentage of the original A still present at IPC.
# IPC (In-Process Control) checks how much of the original reactant A is still present during the reaction.
# Both A and A-salt are counted because the sample preparation
# converts A-salt back to A before the HPLC analysis.
# The IPC requirement is that no more than 1% of A remains.
def ipc_percent(res):
    """IPC result, A + A_salt as a percentage of the A charged.

    The salt is re-protonated during HPLC sample preparation and therefore reports as A.
    """
    return 100 * (res['A'] + res['S']) / N_A0

# Calculate the impurity-to-product ratio as a percentage.
# A very small lower limit on B avoids dividing by zero at the
# beginning of the reaction, when little or no B has formed.
def impurity_percent(res):
    B = res['species']['B']
    return 100 * res['C'] / np.maximum(B, 1e-12)

# Calculate how much heat the reactions release at each saved time.
# This helps to check how much cooling the reactor may need.
def heat_release_kW(res, settings):
    """Rate of heat release by reaction (kW) at every output time, shape (M, N)."""
    # Get the amounts of each species and calculate the rate constants
    # at the temperatures predicted by the model.
    batch = res['batch']
    sp = res['species']
    k1, kr, k2, k3, *_ = _kinetics(batch.params, res['T'], settings.equilibrium)
    V = res['volume']
    # Work out the rate of each reaction using the simulated concentrations.
    # R1 is reversible, R2 forms B and R3 forms the impurity.
    n1 = (k1 * sp['A'] * sp['NaOEt'] - kr * sp['A_salt'] * sp['EtOH']) / V
    n2 = k2 * sp['A_salt']
    n3 = k3 * sp['B'] * sp['NaOEt'] / V
    p = batch.params
    # Multiply each reaction rate by its heat of reaction and add them.
    # Divide by 60 to convert kJ/min into kW.
    return (p[:, 7] * n1 + p[:, 8] * n2 + p[:, 9] * n3) / 60


# Compare the cooling needed to follow the temperature profile with
# the cooling the jacket can provide at the current reactor temperature.
def cooling_duty(res, settings, coolant_C=None):
    """Cooling duty needed to hold the set-point, and the duty the jacket can provide.

    Both are returned in kW with shape (M, N). The available duty assumes coolant at the
    jacket inlet temperature.
    """
    batch = res['batch']
    coolant_C = settings.coolant_C if coolant_C is None else coolant_C
    q_rxn = heat_release_kW(res, settings)
    T = res['T']
    t = res['t']
    # Estimate how quickly the reactor temperature is changing.
    # This is needed because some heat may be stored in the liquid 
    # rather than removed immediately by the cooling jacket.
    dTdt = np.gradient(T, t, axis=0)
    # Include the incoming feed while it is being added. Once feeding finished, 
    # its contribution to the energy balance becomes zero.
    mdot = np.where((t < batch.feed_end)[:, None], (feed_mass_kg(batch.equivalents) / batch.feed_min)[None, :], 0.0)
    m = res['mass']
    cp = settings.cp_kJ_kg_K
    # The required cooling comes from the reaction heat, agitator heat and feed temperature. 
    # This allows for any change in stored thermal energy.
    required = (q_rxn + settings.agitator_W / 1000 + mdot * cp * (batch.feed_T_C - T) / 60
                - m * cp * dTdt / 60)
    # The available cooling depends on UA, the coolant flow and the
    # temperature difference between the reactor and jacket inlet.
    # Both of the cooling duties are given in kW for comparison.
    available = conductance_W_K(res['volume'], settings) * (T - coolant_C) / 1000
    return required, available


# ---------------------------------------------------------------------------
# 3. Reference solver (used for verification only)
# This is another way of solving the same model.
# Unlike the faster batch solver, it follows all eight species directly.
# It is used to check that reducing the main model to three species has not changed the predicted results.
# ---------------------------------------------------------------------------
def reference_solve(recipe, p=BASE, settings=Settings(), t_end=None, energy=False,
                    failure_min=None, T0=None, rtol=1e-10, atol=1e-11):
    """Full eight-species model of a single batch, written independently of the batch solver.

    When energy=True the temperature is also integrated, together with the cumulative heat
    terms needed to check the energy balance.
    """
    t_end = recipe.quench_complete_min if t_end is None else t_end
    n0 = initial_charge()
    nf = feed_charge(recipe.equivalents)
    y0 = [n0[s] for s in SPECIES]
    feed_rate = np.array([nf[s] for s in SPECIES]) / recipe.feed_min
    mw = np.array([MW[s] for s in SPECIES]) / 1000
    m0 = float(np.dot(y0, mw))
    # When checking the energy balance, temperature is also tracked along with the
    # the accumulated heat from reaction, cooling, feeding and stirring.
    if energy:
        y0 = y0 + [recipe.T_C if T0 is None else T0, 0.0, 0.0, 0.0, 0.0]

    # Calculate the rate constants at the current temperature, using
    # Arrhenius and the chosen treatment of the equilibrium constant.
    def k_of_T(Tc):
        f = (1 / T_REF_K - 1 / (Tc + 273.15)) / R_GAS
        k1, k2, k3 = (p[i] * math.exp(p[i + 3] * f) for i in range(3))
        K = p[6] * math.exp(-p[7] * 1000 * f) if settings.equilibrium == 'vanthoff' else p[6]
        return k1, k1 / K, k2, k3

    # Split the calculation when feeding ends or cooling fails, as
    # the reactor operating conditions change at these times.
    breaks = sorted({0.0, t_end, *[b for b in (recipe.feed_min, failure_min) if b and 0 < b < t_end]})
    ts_all, ys_all = [], []
    for lo, hi in zip(breaks[:-1], breaks[1:]):
        feeding = lo < recipe.feed_min
        cooling = failure_min is None or lo < failure_min

        # These equations calculate how the amounts of all eight
        # species change due to the reactions and incoming feed.
        def rhs(y, t):
            n = np.array(y[:8])
            m = float(n @ mw)
            V = m / settings.rho_kg_L
            Tc = y[8] if energy else recipe.T_C
            k1, kr, k2, k3 = k_of_T(Tc)
            c = n / V
            r = np.array([k1 * c[0] * c[4] - kr * c[1] * c[5], k2 * c[1], k3 * c[2] * c[4]]) * V
            # The stoichiometric matrix converts reaction rates into species production and consumption rates.
            dn = STOICH @ r + (feed_rate if feeding else 0)
            if not energy:
                return list(dn)
            mdot = float(feed_rate @ mw) if feeding else 0.0
            q = p[7] * r[0] + p[8] * r[1] + p[9] * r[2]
            G = float(conductance_W_K(V, settings)) * 0.06 if cooling else 0.0
            qcool = G * (Tc - settings.coolant_C)
            qfeed = mdot * settings.cp_kJ_kg_K * (recipe.feed_T_C - Tc)
            qstir = settings.agitator_W * 0.06
            # The energy balance combines reaction heat, jacket cooling,
            # feed heating/cooling and agitator heat to calculate dT/dt.
            dT = (q - qcool + qfeed + qstir) / (m * settings.cp_kJ_kg_K)
            return list(dn) + [dT, q, qcool, qfeed, qstir]

        grid = np.linspace(lo, hi, max(3, int((hi - lo) / 0.5) + 1))
        # Solve this section using odeint, independently of the BDF solver used in the main batch model
        ys = odeint(rhs, y0, grid, rtol=rtol, atol=atol, mxstep=100000)
        ts_all.append(grid if not ts_all else grid[1:])
        ys_all.append(ys if not ys_all else ys[1:])
        # Carry the final amounts and temperature into the next section.
        y0 = list(ys[-1])
    t = np.concatenate(ts_all)
    y = np.concatenate(ys_all)
    # Collect the results into the same kind of time-based output
    # used for checking the main reactor simulation.
    out = dict(t=t, **{s: y[:, i] for i, s in enumerate(SPECIES)})
    out['mass'] = y[:, :8] @ mw
    if energy:
        out['T'] = y[:, 8]
        # Keep the accumulated heat terms so the verification.py file can check that
        # the energy entering and leaving the reactor balances.
        out['Q_rxn'], out['Q_cool'], out['Q_feed'], out['Q_stir'] = y[:, 9], y[:, 10], y[:, 11], y[:, 12]
    return out
