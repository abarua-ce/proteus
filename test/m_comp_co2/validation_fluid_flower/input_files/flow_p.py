"""
FluidFlower flow problem for the NEW compositional model `proteus.m_comp_co2`.

UNIT SYSTEM: PHYSICAL SI -- pressure in PASCALS, length in m, time in SECONDS.
This is NOT the head-form of the old mphase_co2 case.  The compositional flash
runs in SI internally (Pa, mol/m^3) at a fixed T = 20 degC, fresh water
(m_NaCl = 0) -- both hard-coded in m_comp_co2.h for now.

Primary variables (Python labels are still ['p_w','S_n'] but the kernel reads
slot 1 as z):
  slot 0 :  p   = aqueous pressure                       [Pa]
  slot 1 :  z   = overall CO2 mole fraction              [-]   (NOT saturation)

Petrophysics: Nordbotten et al. Final Benchmark Description, transcribed in
test/mphase_co2/validation_fluid_flower/FluidFlower_facies_parameters.md.
  k [m^2] (Table 3), phi (Table 4), S_wi (Table 5), p_d [Pa] (Table 6),
  krg* end-point gas relperm (Table 5).  Conversions (all SI):
    Ksw_types = k / mu_w        [m^2/(Pa.s)]   (kernel wants K/mu_w, NOT K_w[m/s])
    alphaBC   = 1 / p_d          [1/Pa]
    thetaR    = S_wi * phi ,  thetaSR = phi - thetaR
  mu_w = 1.0e-3 Pa.s ; mu_g = 1.48e-5 Pa.s ; mu_n = mu_g/mu_w = 0.0148.

Boundaries (FBD sec. 2.1): bottom/left/right closed; TOP open -> Dirichlet p
(hydrostatic to the free water table H_WT = 1.50 m).  z is no-flow on every face
(gas sealed -- the comp-1 boundary is no-flow, which is what the new comp-0
open-pressure boundary pairs with).  CO2 enters via two interior disk sources.

Per-rock closure variant (T5 of proteus/m_comp_co2/Z_ACROSS_ROCK_INTERFACES.md):
validation_FF_moose_like with per_rock_closure=True -- one capillary pressure
per node and one gas saturation per incident rock at nodes shared by several
rocks, so a seal element sees its own S_g = 0 under a pool in the sand and the
entry pressure acts.  Everything else (cE=0, FCT off, petrophysics, S_gr,
injection, mesh, time stepping) matches validation_FF_moose_like.
"""
from proteus import Domain
from proteus.default_p import *
from proteus.m_comp_co2 import m_comp_co2

import numpy as np

try:
    from .domain import domain, vertices, triangleOptions
except ImportError:
    from domain import domain, vertices, triangleOptions


nd = 2
nLevels = 1

Lx = max(v[0] for v in vertices)
Lz = max(v[1] for v in vertices)

# --- physical constants (SI) -----------------------------------------------
P_ATM   = 1.013e5      # atmospheric pressure at the free water table [Pa]
G_MAG   = 9.81         # gravity [m/s^2]
# Brine-density reference state.  The compositional aqueous-flux gravity in the
# kernel uses the FLASH mass density rho_a*Mbar_a = brine_molar_density(p)*M_H2O
# (at X=0, fresh water m_NaCl=0).  We set RHO_W to that EXACT base value, drawn
# from the SAME EOS the kernel compiles, so the hydrostatic profile below cancels
# the buoyant flux to machine precision (dp/dy = -rho_a(p) g exactly).
#   Hardcoding 998.21 left a CONSTANT 0.006 kg/m^3 offset from the kernel base
#   (Kell rho_w(20 C) = 998.2041) -> a permanent ~ -0.058 Pa/m body force, i.e. a
#   spurious buoyant brine flux ~5e-7 m/s that does NOT decay post-shut-in, so
#   ponded free gas could never go quiescent and persist.  Computing RHO_W from
#   the EOS zeros that residual (~2e-12 Pa/m) and can never drift out of sync.
# (Benchmark fidelity to the saline 1002 kg/m^3 would instead require setting the
#  kernel salinity m_NaCl to match -- a separate change.)
T_BRINE_C   = 20.0           # kernel-hardcoded isothermal temperature [degC]
C_F_BRINE   = 4.5e-10        # isothermal brine compressibility [1/Pa]   (= eos)
P_REF_BRINE = 1.01325e5      # brine-density reference pressure  [Pa]    (= eos)
M_H2O_KG    = 0.018015       # water molar mass [kg/mol]          (= eos M_H2O_KG)
# Full-precision value of co2_brine_eos.brine_molar_density(T_BRINE_C,
# P_REF_BRINE/1e5, x_CO2=0.0) * M_H2O_KG.  co2_brine_eos.py is untracked in git,
# so it is not in the sdist-installed proteus; the value is pasted unrounded.
RHO_W = 998.2041322005837
MU_W    = 1.0e-3       # brine viscosity [Pa.s]
MU_G    = 1.48e-5      # CO2 gas viscosity [Pa.s]
H_WT    = 1.50         # free water-table elevation above the bottom [m]
DARCY   = 9.869233e-13 # 1 Darcy in m^2

gravity = np.array([0.0, -G_MAG, 0.0])

# --- six FluidFlower sands + sealed fault (SI; facies md tables) ------------
# key : (k [m^2], lambdaBC, p_d [Pa], thetaR, thetaSR, krn_end=krg*, S_gr)
# S_gr = residual (trapped) gas saturation, benchmark Flemisch Table 2 "Sg,i"
# (Nordbotten Table 5 imbibition endpoint).  Gas-only Brooks-Corey trapping:
# k_rn -> 0 for S_g <= S_gr (immobile); k_rw and p_c keep the drainage Se.
# p_d for E/F/G measured ~0 (below detection) -> regularised to 10 Pa
# (CSIRO/Flemisch convention).  lambdaBC = 2.0 (Flemisch participant consensus;
# the benchmark does not provide a pore-size index -- a modelling choice).
LAM = 2.0
PD_EFG = 10.0          # regularised entry pressure for E/F/G [Pa]
# Left-leak fix (11-17): E/F/G p_d Leverett-scaled, p_d ~ sqrt(phi/k), anchored at
# F = PD_EFG (the injection sand keeps its value).  sqrt(phi/k): E 15080, F 10231,
# G 6899 -> E 14.74, G 6.74 Pa.  Gas in the fault (G) must reach p_c 14.74 Pa
# (S_g > ~0.75) to enter E, so it stays in the fault instead of leaking left.
PD_E = PD_EFG * 15080.0 / 10231.0
PD_G = PD_EFG * 6899.0 / 10231.0
SAND = {
    "ESF":   (4.3427e-11, LAM, 1471.5, 0.1392, 0.2958, 0.09, 0.14),
    "C":     (4.6681e-10, LAM,  294.3, 0.0609, 0.3741, 0.05, 0.10),
    "D":     (1.0955e-09, LAM,   98.1, 0.0528, 0.3872, 0.02, 0.08),
    "E":     (1.9788e-09, LAM, PD_E,   0.0540, 0.3960, 0.10, 0.06),
    "F":     (4.2033e-09, LAM, PD_EFG, 0.0528, 0.3872, 0.11, 0.13),
    "G":     (9.4547e-09, LAM, PD_G,   0.0450, 0.4050, 0.16, 0.06),
    # FAULT (flag 15): silicone-sealed -- keep ESF (seal) params.
    "FAULT": (4.3427e-11, LAM, 1471.5, 0.1392, 0.2958, 0.09, 0.14),
}

# region flag (1..16) -> sand (same mapping as the old head-form case)
FLAG_TO_SAND = {
     1: "G",   2: "ESF",  3: "C",      4: "D",
     5: "E",   6: "F",    7: "D",      8: "E",
     9: "C",  10: "D",   11: "ESF",   12: "F",
    13: "G",  14: "G",   15: "FAULT", 16: "G",
    # 11-17: lower-left fault fill per the benchmark sketch (domain.py seeds 17-20)
    17: "C",  18: "E",   19: "G",     20: "D",
}

nMediaTypes = 20
Ksw_types       = np.zeros((nMediaTypes + 1, nd), 'd')   # K/mu_w [m^2/(Pa.s)]
vgm_n_types     = np.zeros(nMediaTypes + 1, 'd')         # BC lambda
vgm_alpha_types = np.zeros(nMediaTypes + 1, 'd')         # 1/p_d [1/Pa]
thetaR_types    = np.zeros(nMediaTypes + 1, 'd')
thetaSR_types   = np.zeros(nMediaTypes + 1, 'd')
krnEnd_types    = np.zeros(nMediaTypes + 1, 'd')
S_gr_types      = np.zeros(nMediaTypes + 1, 'd')         # residual gas saturation

# index 0 is a fallback m_comp_co2 reads unconditionally -> default to sand G.
for flag in range(nMediaTypes + 1):
    k_m2, lam, p_d, thetaR, thetaSR, krn_end, S_gr = SAND[FLAG_TO_SAND.get(flag, "G")]
    Ksw_types[flag, :]    = k_m2 / MU_W       # [m^2/(Pa.s)]
    vgm_n_types[flag]     = lam
    vgm_alpha_types[flag] = 1.0 / p_d         # [1/Pa]
    thetaR_types[flag]    = thetaR
    thetaSR_types[flag]   = thetaSR
    krnEnd_types[flag]    = krn_end
    S_gr_types[flag]      = S_gr


# --- CO2 injection (FBD sec. 2.6): two interior disk sources ----------------
# Benchmark protocol: constant 10 mL/min (sccm) of gaseous CO2 per port.
# Converted to the MOLAR volumetric source density [mol/(m^3 s)] the kernel adds
# to the CO2 (comp-1) equation on the disk nodes:
#   Q_vol = 10 mL/min                    = 1.667e-7 m^3/s   (gas, ~20 C, 1 atm)
#   Q_mol = Q_vol * rho_CO2 / M_CO2      = 6.82e-6 mol/s    per port (physical 3-D)
#   rate  = Q_mol / RIG_DEPTH / (pi r^2)                    [mol/(m^3 s)]
# The 2-D equations are written per unit out-of-plane depth, so the physical rig
# aperture enters ONLY here, fixing the source DENSITY: dividing by the thin
# aperture concentrates the injected CO2 to the true per-pore-volume rate (using
# 1.0 m would under-inject ~40x and no free gas would form).  RIG_DEPTH is the
# curved-rig thickness (FBD sec. 2.1: 0.019 m at the sides to 0.028 m at the
# centre); 0.025 m is the representative value near the mid-domain ports.
# INJ_RADIUS spreads the point port over a small disk to relax the near-port
# CFL; INJ_RATE rescales as 1/r^2, so the total injected mass is unchanged.
RHO_CO2_STD = 1.8          # kg/m^3 (gaseous CO2, ~20 C, 1 atm)
M_CO2_KG    = 0.04401      # kg/mol
Q_VOL       = 10.0e-6 / 60.0                    # 10 mL/min -> m^3/s
Q_MOL       = Q_VOL * RHO_CO2_STD / M_CO2_KG    # mol/s per port (physical 3-D)
RIG_DEPTH   = 0.025                             # out-of-plane aperture [m] (FBD: 0.019-0.028)
INJ_RADIUS  = 0.04                              # numerical source-disk radius [m]
INJ_RATE    = Q_MOL / RIG_DEPTH / (np.pi * INJ_RADIUS ** 2)   # [mol/(m^3 s)]

# Schedule in SECONDS (FBD sec. 2.6):
#  port 1 @ (0.90,0.30): inject 0 .. 5 h
#  port 2 @ (1.70,0.70): start at +2 h 15 min, run 2 h 45 min (both end at 5 h)
HOUR = 3600.0
INJ_RAMP_TAU = 10.0        # tanh ramp [s] so Newton tracks breakthrough
injection_ports = [
    (0.90, 0.30, INJ_RATE, INJ_RADIUS, 0.0,            5.0 * HOUR),
    (1.70, 0.70, INJ_RATE, INJ_RADIUS, 2.25 * HOUR,    5.0 * HOUR),
]


LevelModelType = m_comp_co2.LevelModel
coefficients = m_comp_co2.Coefficients(
    nd,
    Ksw_types,
    vgm_n_types,
    vgm_alpha_types,
    thetaR_types,
    thetaSR_types,
    gravity=gravity,
    density=RHO_W,            # brine ref density [kg/m^3] (velocity-EOS only)
    beta=4.5e-10,            # brine compressibility [1/Pa] (velocity-EOS only)
    rho_n=1.8,               # CO2 ref density -- vestigial (flash gives rho_g)
    p_ref_n=0.0,             # constant-rho_n path (comp-1 boundary inert here)
#    Dm=5.0e-9,
    PSK_TYPE='BC',           # Brooks-Corey (vgm_n_types reused as lambda)
    diagonal_conductivity=True,
    STABILIZATION_TYPE=2,    # EntropyViscosity
    ENTROPY_TYPE=1,
    LUMPED_MASS_MATRIX=False,
    FCT=False,               # FCT limiter OFF for now (low-order, stable)
    num_fct_iter=0,
    cE=0.0, uL=0.0, uR=1.0, cK=1.0,   # cE=0: no entropy viscosity on z (upwind fluxes only)
    outputQuantDOFs=False,
    # Dissolution is handled by the inline flash (the kinetic R_diss is retired);
    # leave the legacy knobs disabled.
    k_d=0.0, c_sat=1.0, dissolution_mode='kinetic', X_sat=0.0,
    injection_ports=injection_ports,
    injection_ramp_tau=INJ_RAMP_TAU,
    # CONSISTENT (Galerkin) point source, MOOSE DiracKernel form: concentrate the
    # CO2 at the containing element (high local S_g) instead of diluting it over
    # the INJ_RADIUS disk -- the point-vs-disk lever for the over-dissolution.
    # Total injected mass is unchanged (Q_port = INJ_RATE*pi*INJ_RADIUS^2).
    # Set False to recover the legacy lumped disk source.
    injection_point_source=True,
    krn_end_types=krnEnd_types,
    S_gr_types=S_gr_types,
    mu_n=MU_G / MU_W,        # gas/brine viscosity ratio = 0.0148
    reconstruct_velocity_rt0=False,
    per_rock_closure=True,
    # 11-17: slab-averaged (ve) closure + PD_E/PD_G (left-leak fix); compare with
    # refFB_ve (same deck, p_d = 10).  The earlier uniform-closure p_d = 10 run
    # (per_rock_ve=False, = refFB to round-off) is in old_pd10_t37h/.
    # 11-17 (2nd): + lower-left fault fill (flags 17-20, domain.py); the
    # all-G fault run with the same deck is in old_pdlev/.
    per_rock_ve=True,
)


# --- Compressible-hydrostatic reference profile ----------------------------
# The kernel's aqueous-flux gravity uses the compressible flash brine density
# rho_a(p) = RHO_W * exp(C_F*(p - P_REF)).  A constant-density hydrostatic profile
# (p = P_ATM + RHO_W*g*(H_WT-y)) leaves a residual body force dp/dy + rho_a*g that
# the no-flow bottom can't balance -> a PERMANENT spurious buoyant brine flux that
# never lets the brine go quiescent, so ponded free gas can't persist at
# equilibrium.  This profile solves dp/dy = -rho_a(p)*g exactly (separable ODE),
# p(H_WT)=P_ATM; combined with RHO_W taken from the EOS (above) the quiescent bulk
# has ZERO buoyant flux (~2e-12 Pa/m).  C_F_BRINE/P_REF_BRINE are defined above and
# MUST match co2_brine_eos.

def hydrostatic_p(y):
    A = np.exp(-C_F_BRINE * (P_ATM - P_REF_BRINE))
    return P_REF_BRINE - (1.0 / C_F_BRINE) * np.log(A - C_F_BRINE * RHO_W * G_MAG * (H_WT - y))


# --- Initial conditions ----------------------------------------------------
class IC_p:
    """Compressible-hydrostatic brine pressure (see hydrostatic_p): integrates
    dp/dy = -rho_a(p)*g so the initial state carries zero buoyant flux and the
    bulk stays quiescent."""
    def uOfXT(self, x, t):
        return hydrostatic_p(x[1])


class IC_z:
    """Domain initially 100% water-filled, no CO2: z = 1e-5 (single-phase
    brine, below CO2 solubility X_eq ~ 6e-4)."""
    def uOfXT(self, x, t):
        return 1.0e-5


initialConditions = {0: IC_p(), 1: IC_z()}


# --- Boundary conditions (FBD sec. 2.1) ------------------------------------
# Top: open -> Dirichlet p (hydrostatic to the water table).  Bottom/left/right
# closed.  z (gas) no-flow on every face (sealed).  Top detected by y ~ Lz.
TOL = 1.0e-6


def _on_top(x):
    return x[1] > Lz - TOL


def getDBC_p(x, flag):
    if _on_top(x):
        return lambda x, t: hydrostatic_p(x[1])
    return None


def getDBC_z(x, flag):
    return None          # z Dirichlet nowhere -> gas sealed


dirichletConditions = {0: getDBC_p, 1: getDBC_z}
fluxBoundaryConditions = {0: 'noFlow', 1: 'noFlow'}


def getNoFlow_p(x, flag):
    if _on_top(x):
        return None      # top governed by Dirichlet
    return lambda x, t: 0.0


def getNoFlow_z(x, flag):
    return lambda x, t: 0.0


advectiveFluxBoundaryConditions = {0: getNoFlow_p, 1: getNoFlow_z}
diffusiveFluxBoundaryConditions = {0: {0: getNoFlow_p, 1: getNoFlow_z},
                                   1: {0: getNoFlow_p, 1: getNoFlow_z}}
