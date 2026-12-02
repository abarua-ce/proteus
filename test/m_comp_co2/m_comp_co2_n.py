from proteus import *
from proteus.default_n import *
from m_comp_co2_p import *

# Numerics deck for the m_comp_co2 regression cases; the case comes from
# m_comp_co2_p.py (Context option "case").  Run with direct LU (see there).
timeIntegrator = ForwardIntegrator
timeIntegration = m_comp_co2.ThetaScheme
timeOrder = 1
nLevels = 1

femSpaces = {0: C0_AffineLinearOnSimplexWithNodalBasis,
             1: C0_AffineLinearOnSimplexWithNodalBasis}
# Vertex (Lobatto) quadrature; per_rock_closure requires it on the boundary.
elementQuadrature = SimplexLobattoQuadrature(nd, 1)
elementBoundaryQuadrature = SimplexLobattoQuadrature(nd - 1, 1)

massLumping = False
# The open-boundary cases select the per-phase two-point flux on p-Dirichlet
# faces; every other case keeps the IIPG flux.
if CASE in OPEN_FLUX_CASES + ("rock_front",):
    numericalFluxType = m_comp_co2.NumericalFlux
else:
    numericalFluxType = Advection_DiagonalUpwind_Diffusion_IIPG_exterior
shockCapturing = None

rtol_u[0] = 1.0e-3
atol_u[0] = 1.0e-3
rtol_u[1] = 1.0e-3
atol_u[1] = 1.0e-3

stepController = HeuristicNL_dt_controller
dtNLreduceFactor = 0.5
dtNLfailureReduceFactor = 0.5
stepExact = True

multilevelNonlinearSolver = Newton
levelNonlinearSolver = Newton
nonlinearSmoother = NLJacobi
fullNewtonFlag = True
tolFac = 0.0
maxNonlinearIts = 25

matrix = SparseMatrix
multilevelLinearSolver = KSP_petsc4py
levelLinearSolver = KSP_petsc4py
linearSmoother = None
linTolFac = 1.0e-3
l_atol_res = 1.0e-3

parallelPartitioningType = MeshParallelPartitioningTypes.node

if CASE in REST_CASES:
    # Regular triangular mesh on the box.
    nnx = 41 if CASE == "slug" else 5
    nny = {"segregation": 61, "gas_vent": 61, "diffusion": 81}.get(CASE, 41)
    # (DT [s], T [s], nDTout): a transient that must decay or move gets the
    # smaller DT; the exact rest states hold at 1e3 s.
    DT, T, nDTout = {
        "static":         (1.0e3, 2.0e4, 20),
        "hydrostatic":    (1.0e2, 1.0e4, 50),
        "segregation":    (1.0e2, 5.0e4, 50),
        "open_top":       (1.0e3, 2.0e4, 20),
        "open_top_stab2": (1.0e3, 2.0e4, 20),
        "open_top_flux":  (1.0e3, 2.0e4, 20),
        # throughflow: ~6.7 pore volumes (3e4 s each); gas_vent as segregation.
        "throughflow":    (1.0e3, 2.0e5, 40),
        "gas_vent":       (1.0e2, 5.0e4, 50),
        # front: Courant ~0.2 (dt = 150 s: the controller steps once per output
        # interval, so nDTout sets dt); the z_in step at y ~ 0.5 m at T.
        "front":          (1.5e2, 1.5e4, 100),
        # slug: h = 0.01 m, |v| = 4.7e-5 m/s -> dt = 45 s is Courant ~0.2; the square
        # moves 0.15 m in x and in y (centre 0.1 -> 0.25) in 4.5e3 s.
        "slug":           (4.5e1, 4.5e3, 100),   # dt = 45 s (one step per output)
        # diffusion: h = 0.0125 m, dt = T / nDTout = 200 s (the controller steps once
        # per output interval, so nDTout sets dt; Dm dt / h^2 = 1.3); Dm T = 0.02 m^2,
        # so the step spreads ~0.14 m.
        "diffusion":      (2.0e2, 2.0e4, 100),
    }[CASE]
    nonlinearIterationsFloor = 7
    nonlinearIterationsCeil = 14
    dtNLgrowFactor = 1.0 if CASE in ("front", "slug", "diffusion") else 1.2
    useInitialGuessPredictor = True
    nl_atol_res = 1.0e-8
    if CASE in THROUGH_CASES + ("slug", "diffusion"):
        # Small CO2 inventory (0.02 mol): the per-step CO2 balance is dt * sum of the
        # CO2 residual Newton stops at, and the residual norm is dominated by the H2O
        # rows.  In brine the flash is exact (X = z), the step is nearly linear and
        # one iteration already gets ||r|| below 1e-11 (balance 1.7e-7; 1e-14 is
        # below round-off and does not converge).  So also require the z increment
        # to be small relative to z: that forces the second, quadratic iteration and
        # the balance is round-off (1e-14).
        nl_atol_res = 1.0e-11
        levelNonlinearSolverConvergenceTest = 'r_and_du'   # the level Newton's test
        nonlinearSolverUNorm = ('component', 1)
        nl_rtol_du = 1.0e-6
        nl_atol_du = 1.0e-16
    if CASE == "gas_vent":
        # The per-step balance is dt * the residual Newton stops at: 1e-8 gives
        # 2e-8 of the inventory.  The two-phase steps do not reach the 1e-11 of the
        # brine-only cases above (the run stops at t ~ 2e3 s), so 1e-9 (balance 4e-9).
        nl_atol_res = 1.0e-9
    maxLineSearches = 5
else:
    # rock_column: first step DT = 1 s (default_n), outputs every 300 s.
    T = opts.T
    nDTout = max(1, int(round(T / 300.0)))
    nonlinearIterationsFloor = 10
    nonlinearIterationsCeil = 20
    dtNLgrowFactor = 1.5
    useInitialGuessPredictor = False
    nl_atol_res = 1.0e-10    # per-unit-depth molar fluxes on a 0.02 m strip are small
    maxLineSearches = 20
    maxSolverFailures = 1000
    if CASE == "rock_front":
        # dt = 100 s from the first step (Courant ~0.2 at 1e-5 m/s, 5 mm layers); the
        # controller steps once per output interval.  (1e-15 did not converge in the
        # first step; the CO2 inventory is only ~1e-5 mol per unit depth.)
        T, nDTout, DT = 1.2e4, 120, 100.0
        dtNLgrowFactor = 1.0
        nl_atol_res = 1.0e-9
