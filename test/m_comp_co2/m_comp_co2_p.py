"""
Physics deck for the m_comp_co2 regression cases (test_m_comp_co2.py).

The case is a Context option, e.g.

    parun m_comp_co2_p.py m_comp_co2_n.py -C "case='segregation'" \\
          -P '-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist'

Direct LU is required: with the KSP default and linTolFac = 1e-3 the inexact
Newton step stalls just above nl_atol_res (open_top stops at t = 2.9 s).

The model is SI: p in Pa, Ksw_types = k/mu_w [m^2/(Pa s)], beta [1/Pa], gravity
[m/s^2]; T = 20 C and fresh brine are fixed in the kernel.  Slot 1 is z, the
overall CO2 mole fraction: z below X_eq ~ 6e-4 is single-phase brine.

Rest and conservation cases, 0.1 m x 1 m column, FCT off:

  static          STAB 0, no gravity, uniform p and z: an exact steady state
  hydrostatic     STAB 2 (BC), hydrostatic brine at rest, closed
  segregation     STAB 2, gas band at the bottom of a closed column, must rise
  open_top        STAB 0, hydrostatic brine with a pressure-Dirichlet top
  open_top_stab2  STAB 2, the same through the EV boundary path

Open p-Dirichlet boundary as a per-phase two-point flux for both components
(numericalFluxType = m_comp_co2.NumericalFlux in the numerics deck; open CO2
faces: getDBC_z = inflow composition, CO2 advective flux None, 'outFlow'; see
proteus/kernels/OPEN_TOP_BOUNDARY.md), same column:

  open_top_flux   open_top_stab2 with the two-point boundary flux: at rest,
                  the boundary flux must vanish and z must stay z0
  throughflow     p-Dirichlet top and bottom, bottom DP above hydrostatic, so
                  brine flows up; inflow z_BC = 2e-5 into z0 = 1e-5: z -> z_BC
                  and both components balance with the boundary fluxes
  gas_vent        free-gas band (z = 2e-3) between 0.65 and 0.85 m in saturated
                  brine under an open top: the gas rises and vents
  front           throughflow at a fixed dt = 150 s (Courant ~0.2) to T = 1.5e4 s:
                  the z_in step is at y ~ 0.5 m (FCT front test)
  slug            0.4 m square, every face open with p = hydrostatic + an oblique
                  gradient (pore velocity 3.3e-5 m/s in x and in y): a square of
                  dissolved CO2 (z = 2e-4 in 1e-5) moves diagonally (2-D FCT test)

Aqueous molecular diffusion (Coefficients Dm, STAB 2), same column:

  diffusion       closed, no gravity, p uniform, single-phase brine with a step
                  z = 2e-4 below y = 0.5 m and 1e-5 above, Dm = 1e-6 m^2/s
                  (large, so the step spreads ~0.14 m in 2e4 s): z follows the
                  closed-column heat-equation solution dz/dt = Dm d2z/dy2

Option Dm: aqueous molecular diffusion [m^2/s]; 0 = case default (1e-6 for
diffusion, off otherwise).  Option stab (rest cases): STABILIZATION_TYPE
override, e.g. "case='diffusion' stab=0" runs the diffusion case through the
Galerkin (STAB 0) path.

Option fct=True (STAB 2 cases): semi-implicit composition FCT
(proteus/kernels/FCT_COMPOSITION.md); it needs cE = 0, which it sets.

Per-rock nodal closure (proteus/kernels/Z_ACROSS_ROCK_INTERFACES.md):

  rock_column     0.02 m x 0.2 m strip, C sand / ESF / C sand, closed, free
                  gas starting 0.02 m below the ESF.  The pooled gas column
                  stays below the 0.12 m that would lift it over the ESF entry
                  pressure (1471.5 Pa against 294.3 Pa for C), so with the
                  closure on the ESF interior stays free of gas.
                  Options: per_rock_closure (True), one_rock (False: True
                  makes the ESF layer C sand, so no node is shared by two
                  rocks), T (end time, 1800 s).
"""
from proteus import Context, Domain
from proteus.default_p import *
from proteus.kernels import m_comp_co2

import numpy as np

opts = Context.Options([
    ("case", "static", "static, hydrostatic, segregation, open_top, open_top_stab2, "
                       "open_top_flux, throughflow, gas_vent, front, slug, diffusion, "
                       "rock_column, rock_front"),
    ("Dm", 0.0, "aqueous molecular diffusion [m^2/s]; 0 = case default "
                "(1e-6 for diffusion, off otherwise)"),
    ("stab", -1, "rest cases: STABILIZATION_TYPE (0 or 2); -1 = case default"),
    ("per_rock_closure", True, "rock_column: per-rock nodal closure at rock interfaces"),
    ("one_rock", False, "rock_column: make the ESF layer C sand (no rock interfaces)"),
    ("T", 1800.0, "rock_column: end time [s]; outputs every 300 s"),
    ("fct", False, "rest cases (STAB 2): semi-implicit composition FCT (sets cE = 0)"),
    ("cE", 1.0, "rest cases: entropy-viscosity coefficient on z (FCT needs 0)"),
    ("fct_type", "semi-implicit", "with fct: 'semi-implicit', 'implicit' (FCT_COMPOSITION.md), 'monolithic', 'monolithic-lagged', 'monolithic-full' or 'monolithic-full-lagged'"),
    ("mcl_part", "full", "with fct_type='monolithic-full[-lagged]': 'full' or 'composition' (GENERAL_MCL_IMPLEMENTATION.md)"),
    ("mesh", "structured", "slug: 'structured' (41 x 41 nodes) or 'unstructured' (triangle, h ~ 0.01 m)"),
])
CASE = opts.case
OPEN_FLUX_CASES = ("open_top_flux", "throughflow", "gas_vent", "front", "slug")
THROUGH_CASES = ("throughflow", "front")   # p-Dirichlet top and bottom, brine flows up
REST_CASES = ("static", "hydrostatic", "segregation", "open_top", "open_top_stab2",
              "diffusion") + OPEN_FLUX_CASES
ROCK_CASES = ("rock_column", "rock_front")   # C sand / ESF / C sand strip, per-rock closure
if CASE not in REST_CASES + ROCK_CASES:
    raise ValueError("unknown case {0!r}".format(CASE))
NO_GRAVITY_CASES = ("static", "diffusion")
DM_DIFFUSION = 1.0e-6        # diffusion case: Dm [m^2/s]
Z_HI_DIFFUSION = 2.0e-4      # diffusion case: z below the step (single-phase brine)
DM = opts.Dm if opts.Dm > 0.0 else (DM_DIFFUSION if CASE == "diffusion" else 0.0)

nd = 2
nLevels = 1
name = "m_comp_co2_" + CASE

P_ATM = 1.013e5              # pressure at the top of every column [Pa]
G_MAG = 9.81                 # gravity magnitude [m/s^2]


def getDBC_none(x, flag):
    return None


def getNoFlow(x, flag):
    return lambda x, t: 0.0


if CASE in REST_CASES:
    # ---- 0.1 m x 1 m column, one material ---------------------------------------
    RHO_W_MASS = 998.0       # brine mass density at 20 C, ~1 bar [kg/m^3]
    MU_W = 1.0e-3            # brine dynamic viscosity [Pa s]
    MU_G = 1.5e-5            # CO2 gas dynamic viscosity [Pa s]
    PERM_M2 = 1.0e-11 if CASE in ("segregation", "gas_vent") else 1.0e-12   # ~10 / ~1 Darcy [m^2]
    PHI = 0.30               # porosity
    S_WR = 0.10              # residual brine saturation
    LX, LY = (0.40, 0.40) if CASE == "slug" else (0.10, 1.00)   # width, height [m]
    Z0 = 1.0e-5              # single-phase brine (z well below X_eq)
    # throughflow: bottom p this far above hydrostatic -> Darcy q = (K/mu) DP/LY
    # = 1e-5 m/s, pore velocity 3.3e-5 m/s, one pore volume in 3e4 s.
    DP_THROUGH = 1.0e4       # [Pa]
    Z_IN = 2.0e-5            # throughflow: z of the inflowing brine
    Z_SAT = 6.0e-4           # ~X_eq at ~1 bar, 20 C: saturated brine
    Z_GAS = 2.0e-3           # gas_vent band: free gas, S_g ~ 0.65
    # slug: p = hydrostatic + G_SLUG ((LX - x) + (LY - y)) -> Darcy q = (K/mu) G_SLUG
    # = 1e-5 m/s in x and in y (pore velocity 3.3e-5 m/s each); the square
    # [0.05, 0.15]^2 of z = Z_SLUG in Z0 moves along the diagonal.
    G_SLUG = 1.0e4           # [Pa/m]
    Z_SLUG = 2.0e-4
    SLUG_BOX = (0.05, 0.15)

    Ksw_types = np.array([[PERM_M2 / MU_W, PERM_M2 / MU_W]], 'd')
    vgm_n_types = np.array([2.5], 'd')
    vgm_alpha_types = np.array([1.0e-4], 'd')     # 1/entry pressure ~ 1e4 Pa [1/Pa]
    thetaR_types = np.array([S_WR * PHI], 'd')
    thetaSR_types = np.array([(1.0 - S_WR) * PHI], 'd')

    if CASE == "slug" and opts.mesh == "unstructured":
        # Delaunay triangulation of the square (triangle: q30 quality, max area
        # 5e-5 m^2 -> h ~ 0.01 m, the structured spacing), no aligned diagonals.
        domain = Domain.PlanarStraightLineGraphDomain(
            vertices=[[0.0, 0.0], [LX, 0.0], [LX, LY], [0.0, LY]],
            vertexFlags=[1, 1, 1, 1],
            segments=[[0, 1], [1, 2], [2, 3], [3, 0]],
            segmentFlags=[1, 2, 3, 4],
            regions=[[0.5 * LX, 0.5 * LY]],
            regionFlags=[1])
        domain.writePoly("slug_unstructured")
        triangleOptions = "pq30Dena%.8f" % 5.0e-5   # no "A": one material (0)
    else:
        domain = Domain.RectangularDomain(L=(LX, LY), x=(0.0, 0.0), name="box")
    gravity = np.array([0.0, 0.0] if CASE in NO_GRAVITY_CASES else [0.0, -G_MAG], 'd')

    LevelModelType = m_comp_co2.LevelModel
    coefficients = m_comp_co2.Coefficients(
        nd,
        Ksw_types,
        vgm_n_types,
        vgm_alpha_types,
        thetaR_types,
        thetaSR_types,
        gravity=gravity,
        density=RHO_W_MASS,
        beta=4.5e-10,                 # brine compressibility [1/Pa]
        rho_n=1.8,                    # CO2 ref density (unused by the compositional flux)
        p_ref_n=0.0,
        PSK_TYPE='BC' if CASE == "hydrostatic" else 'VGM',
        diagonal_conductivity=True,
        STABILIZATION_TYPE=(opts.stab if opts.stab >= 0
                            else (0 if CASE in ("static", "open_top") else 2)),
        ENTROPY_TYPE=1,
        LUMPED_MASS_MATRIX=False,
        FCT=bool(opts.fct),
        FCT_TYPE=opts.fct_type,
        mcl_part=opts.mcl_part,
        num_fct_iter=0,
        # diffusion: no graph viscosity, so z spreads by Dm alone
        cE=0.0 if (opts.fct or CASE == "diffusion") else opts.cE, uL=0.0, uR=1.0, cK=1.0,
        outputQuantDOFs=False,
        injection_ports=None,
        mu_n=MU_G / MU_W,
        reconstruct_velocity_rt0=False,
        Dm=DM,
    )

    def p_hydro(y):
        return P_ATM + RHO_W_MASS * G_MAG * (LY - y)

    def p_slug(x):
        return p_hydro(x[1]) + G_SLUG * ((LX - x[0]) + (LY - x[1]))

    class IC_p:
        def uOfXT(self, x, t):
            if CASE in NO_GRAVITY_CASES:
                return P_ATM
            if CASE in THROUGH_CASES:
                return p_hydro(x[1]) + DP_THROUGH * (1.0 - x[1] / LY)   # steady profile
            if CASE == "slug":
                return p_slug(x)
            return p_hydro(x[1])

    class IC_z:
        # segregation: gas-rich band (z = 2e-3, S_g ~ 0.65) below y = 0.3 m with a
        # tanh transition of half-width 0.04 m to saturated brine (z = 6e-4 ~ X_eq).
        # gas_vent: the same gas between 0.65 and 0.85 m, saturated brine elsewhere.
        def uOfXT(self, x, t):
            if CASE == "segregation":
                return Z_SAT + 0.5 * (Z_GAS - Z_SAT) * (1.0 - np.tanh((x[1] - 0.30) / 0.04))
            if CASE == "gas_vent":
                return Z_SAT + 0.5 * (Z_GAS - Z_SAT) * (np.tanh((x[1] - 0.65) / 0.02)
                                                        - np.tanh((x[1] - 0.85) / 0.02))
            if CASE == "slug":
                a, b = SLUG_BOX
                return Z_SLUG if (a <= x[0] <= b and a <= x[1] <= b) else Z0
            if CASE == "diffusion":
                # step at mid-height; the node on it takes the mean, as the exact
                # series does
                y_s = 0.5 * LY
                if abs(x[1] - y_s) < 1.0e-9:
                    return 0.5 * (Z_HI_DIFFUSION + Z0)
                return Z_HI_DIFFUSION if x[1] < y_s else Z0
            return Z0

    initialConditions = {0: IC_p(), 1: IC_z()}

    if CASE.startswith("open_top") or CASE in OPEN_FLUX_CASES:
        # Top face: p pinned to P_ATM (throughflow: also the bottom, DP above
        # hydrostatic); every other face is no-flow.
        def _on_top(x):
            return x[1] > LY - 1.0e-6

        def _on_bottom(x):
            return CASE in THROUGH_CASES and x[1] < 1.0e-6

        def _on_side(x):   # slug: the left, right and bottom faces are open too
            return CASE == "slug" and (x[0] < 1.0e-6 or x[0] > LX - 1.0e-6 or x[1] < 1.0e-6)

        def getDBC_p(x, flag):
            if CASE == "slug" and (_on_top(x) or _on_side(x)):
                return lambda x, t: p_slug(x)
            if _on_top(x):
                return lambda x, t: P_ATM
            if _on_bottom(x):
                return lambda x, t: p_hydro(0.0) + DP_THROUGH
            return None

        def getNoFlow_p(x, flag):
            if _on_top(x) or _on_bottom(x) or _on_side(x):
                return None
            return lambda x, t: 0.0

        if CASE in OPEN_FLUX_CASES:
            # Open CO2 boundary on the p-Dirichlet faces (TADR semantics): z_BC is
            # the composition of brine flowing in; outflow carries the node's own
            # state.  The CO2 advective flux is left free there (None), 0 elsewhere.
            Z_BC = {"open_top_flux": Z0, "throughflow": Z_IN, "front": Z_IN, "gas_vent": Z_SAT,
                    "slug": Z0}[CASE]

            def getDBC_z(x, flag):
                if _on_top(x) or _on_bottom(x) or _on_side(x):
                    return lambda x, t: Z_BC
                return None

            dirichletConditions = {0: getDBC_p, 1: getDBC_z}
            advectiveFluxBoundaryConditions = {0: getNoFlow_p, 1: getNoFlow_p}
            diffusiveFluxBoundaryConditions = {0: {0: getNoFlow_p, 1: getNoFlow_p},
                                               1: {0: getNoFlow_p, 1: getNoFlow_p}}
            fluxBoundaryConditions = {0: 'noFlow', 1: 'outFlow'}
        else:
            dirichletConditions = {0: getDBC_p, 1: getDBC_none}
            advectiveFluxBoundaryConditions = {0: getNoFlow_p, 1: getNoFlow}
            diffusiveFluxBoundaryConditions = {0: {0: getNoFlow_p, 1: getNoFlow},
                                               1: {0: getNoFlow_p, 1: getNoFlow}}
            fluxBoundaryConditions = {0: 'noFlow', 1: 'noFlow'}
    else:
        dirichletConditions = {0: getDBC_none, 1: getDBC_none}
        advectiveFluxBoundaryConditions = {0: getNoFlow, 1: getNoFlow}
        diffusiveFluxBoundaryConditions = {0: {0: getNoFlow, 1: getNoFlow},
                                           1: {0: getNoFlow, 1: getNoFlow}}
        fluxBoundaryConditions = {0: 'noFlow', 1: 'noFlow'}

else:
    # ---- rock_column: one-element strip, node rows 5 mm apart ---------------------
    LX = 0.02                # strip width [m]
    H_LAYER = 0.005          # node-row spacing [m]
    Y_SEAL0, Y_SEAL1, Y_TOP = 0.10, 0.14, 0.20
    NROW = int(round(Y_TOP / H_LAYER)) + 1

    ys = np.linspace(0.0, Y_TOP, NROW)
    vertices = [[0.0, y] for y in ys] + [[LX, y] for y in ys]
    # Boundary flags: 1 bottom, 2 right, 3 top, 4 left; 5 the two rock interfaces.
    vertexFlags = [4] * NROW + [2] * NROW
    vertexFlags[0] = vertexFlags[NROW] = 1
    vertexFlags[NROW - 1] = vertexFlags[2 * NROW - 1] = 3
    segments, segmentFlags = [], []
    for k in range(NROW - 1):
        segments += [[k, k + 1], [NROW + k, NROW + k + 1]]
        segmentFlags += [4, 2]
    segments += [[0, NROW], [NROW - 1, 2 * NROW - 1]]
    segmentFlags += [1, 3]
    for yI in (Y_SEAL0, Y_SEAL1):
        k = int(round(yI / H_LAYER))
        segments.append([k, NROW + k])
        segmentFlags.append(5)
    regions = [[0.5 * LX, 0.5 * Y_SEAL0],
               [0.5 * LX, 0.5 * (Y_SEAL0 + Y_SEAL1)],
               [0.5 * LX, 0.5 * (Y_SEAL1 + Y_TOP)]]
    regionFlags = [1, 1 if opts.one_rock else 2, 1]   # material 1 = C sand, 2 = ESF
    domain = Domain.PlanarStraightLineGraphDomain(vertices=vertices,
                                                  vertexFlags=vertexFlags,
                                                  segments=segments,
                                                  segmentFlags=segmentFlags,
                                                  regions=regions,
                                                  regionFlags=regionFlags)
    domain.writePoly("rock_column")
    # 'p' PSLG, 'A' region attributes, 'e'/'n' edges and neighbours; no 'q'/'a', so
    # no Steiner points: each 5 mm layer is one rectangle split into two triangles.
    triangleOptions = "pAen"

    # Constants and petrophysics: FluidFlower C sand and ESF
    # (test/m_comp_co2/validation_fluid_flower/validation_FF_moose_like/flow_p.py).
    RHO_W = 998.2041322005837
    MU_W = 1.0e-3
    MU_G = 1.48e-5
    gravity = np.array([0.0, -G_MAG, 0.0])

    # key : (k [m^2], lambdaBC, p_d [Pa], thetaR, thetaSR, krn_end, S_gr)
    SAND = {
        "ESF": (4.3427e-11, 2.0, 1471.5, 0.1392, 0.2958, 0.09, 0.14),
        "C":   (4.6681e-10, 2.0, 294.3,  0.0609, 0.3741, 0.05, 0.10),
    }
    MAT_TO_SAND = {0: "C", 1: "C", 2: "ESF"}   # index 0: fallback the kernel reads
    nMat = 3
    Ksw_types = np.zeros((nMat, nd), 'd')
    vgm_n_types = np.zeros(nMat, 'd')
    vgm_alpha_types = np.zeros(nMat, 'd')
    thetaR_types = np.zeros(nMat, 'd')
    thetaSR_types = np.zeros(nMat, 'd')
    krnEnd_types = np.zeros(nMat, 'd')
    S_gr_types = np.zeros(nMat, 'd')
    for m in range(nMat):
        k_m2, lam, p_d, thR, thSR, krn_end, S_gr = SAND[MAT_TO_SAND[m]]
        Ksw_types[m, :] = k_m2 / MU_W
        vgm_n_types[m] = lam
        vgm_alpha_types[m] = 1.0 / p_d
        thetaR_types[m] = thR
        thetaSR_types[m] = thSR
        krnEnd_types[m] = krn_end
        S_gr_types[m] = S_gr

    LevelModelType = m_comp_co2.LevelModel
    coefficients = m_comp_co2.Coefficients(
        nd,
        Ksw_types,
        vgm_n_types,
        vgm_alpha_types,
        thetaR_types,
        thetaSR_types,
        gravity=gravity,
        density=RHO_W,
        beta=4.5e-10,
        rho_n=1.8,
        p_ref_n=0.0,
        PSK_TYPE='BC',                # per_rock_closure needs BC
        diagonal_conductivity=True,
        STABILIZATION_TYPE=2,         # per_rock_closure needs the EV edge path
        ENTROPY_TYPE=1,
        LUMPED_MASS_MATRIX=False,
        FCT=bool(opts.fct),
        FCT_TYPE=opts.fct_type,
        mcl_part=opts.mcl_part,
        num_fct_iter=0,
        cE=0.0, uL=0.0, uR=1.0, cK=1.0,
        outputQuantDOFs=False,
        injection_ports=None,
        krn_end_types=krnEnd_types,
        S_gr_types=S_gr_types,
        mu_n=MU_G / MU_W,
        reconstruct_velocity_rt0=False,
        per_rock_closure=opts.per_rock_closure,
        Dm=DM,
    )

    Y_GAS = 0.08             # top of the initial gas band [m], 0.02 m below the ESF
    Z_GAS = 1.5e-3           # z of the gas band: above X_eq ~ 6e-4, so free gas

    # rock_front: brine with dissolved CO2 (Z_IN_ROCK) pushed up through the strip
    # into brine at Z0_ROCK, single phase (both below X_eq ~ 6.6e-4), across the
    # C/ESF interface at y = 0.10 m.  Both rocks have phi = 0.435, so in steady 1-D
    # flow the pore velocity is the same in both and the exact front is a step at
    # y = (volume in) / (phi LX).  DP_ROCK over the series resistance
    # mu (0.16 m / K_C + 0.04 m / K_ESF) gives a pore velocity of ~1e-5 m/s.
    Z0_ROCK, Z_IN_ROCK = 1.0e-4, 3.0e-4
    DP_ROCK = 5.5            # bottom p above hydrostatic [Pa]

    class IC_p:
        """Hydrostatic brine pressure with P_ATM at the top (rock_front: + DP_ROCK linear)."""
        def uOfXT(self, x, t):
            p = P_ATM + RHO_W * G_MAG * (Y_TOP - x[1])
            if CASE == "rock_front":
                p += DP_ROCK * (1.0 - x[1] / Y_TOP)
            return p

    class IC_z:
        """rock_column: gas band below Y_GAS, CO2-free brine above.  rock_front: Z0_ROCK."""
        def uOfXT(self, x, t):
            if CASE == "rock_front":
                return Z0_ROCK
            return Z_GAS if x[1] < Y_GAS + 1.0e-9 else 0.0

    initialConditions = {0: IC_p(), 1: IC_z()}

    if CASE == "rock_front":
        # Open bottom and top (two-point boundary flux, m_comp_co2.NumericalFlux in the
        # numerics deck): p Dirichlet, z_BC = Z_IN_ROCK is the inflowing composition;
        # the sides are no-flow.
        def _open(x):
            return x[1] < 1.0e-6 or x[1] > Y_TOP - 1.0e-6

        def getDBC_p(x, flag):
            if x[1] < 1.0e-6:
                return lambda x, t: P_ATM + RHO_W * G_MAG * Y_TOP + DP_ROCK
            if x[1] > Y_TOP - 1.0e-6:
                return lambda x, t: P_ATM
            return None

        def getDBC_z(x, flag):
            return (lambda x, t: Z_IN_ROCK) if _open(x) else None

        def getNoFlow_open(x, flag):
            return None if _open(x) else (lambda x, t: 0.0)

        dirichletConditions = {0: getDBC_p, 1: getDBC_z}
        advectiveFluxBoundaryConditions = {0: getNoFlow_open, 1: getNoFlow_open}
        diffusiveFluxBoundaryConditions = {0: {0: getNoFlow_open, 1: getNoFlow_open},
                                           1: {0: getNoFlow_open, 1: getNoFlow_open}}
        fluxBoundaryConditions = {0: 'noFlow', 1: 'outFlow'}
    else:
        # Closed box: no Dirichlet, no-flow on every face, so CO2 and H2O are conserved.
        dirichletConditions = {0: getDBC_none, 1: getDBC_none}
        fluxBoundaryConditions = {0: 'noFlow', 1: 'noFlow'}
        advectiveFluxBoundaryConditions = {0: getNoFlow, 1: getNoFlow}
        diffusiveFluxBoundaryConditions = {0: {0: getNoFlow, 1: getNoFlow},
                                           1: {0: getNoFlow, 1: getNoFlow}}
