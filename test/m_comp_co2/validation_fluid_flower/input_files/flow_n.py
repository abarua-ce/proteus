from proteus import *
from proteus.default_n import *
from flow_p import *
from proteus.default_so import *


timeIntegrator  = ForwardIntegrator
timeIntegration = m_comp_co2.ThetaScheme       # backward-Euler (implicit)
timeOrder       = 1

# Mesh comes from the PSLG + triangleOptions in domain.py (Triangle); no nnx/nny.
nLevels = 1

# Time stepping is in SECONDS.  Injection runs 0..5 h (18000 s); the controller
# grows dt from a small step through the sharp near-port transient.  Total run
# T = 48 h covers the 5 h injection plus post-injection monitoring (FBD sec. 2.6
# monitors CO2 transport for 5 days -- raise T to 120 h for the full window).
HOUR    = 3600.0
T       = 120.0 * HOUR        # 172800 s = 48 h (5 h injection + monitoring)
nDTout  = 720
DT      = int(T / nDTout)    # reporting interval [s]


rtol_u[0] = 1.0e-3
atol_u[0] = 1.0e-3
rtol_u[1] = 1.0e-3
atol_u[1] = 1.0e-3

stepController           = HeuristicNL_dt_controller
nonlinearIterationsFloor = 10 #7
nonlinearIterationsCeil  = 20 #14
dtNLgrowFactor           = 1.5        # MOOSE Brine-CO2 Theis deck growth_factor
dtNLreduceFactor         = 0.5
dtNLfailureReduceFactor  = 0.5
useInitialGuessPredictor = False #True
stepExact                = True

femSpaces = {0: C0_AffineLinearOnSimplexWithNodalBasis,
             1: C0_AffineLinearOnSimplexWithNodalBasis}

elementQuadrature         = SimplexLobattoQuadrature(nd, 1)
elementBoundaryQuadrature = SimplexLobattoQuadrature(nd - 1, 1)

massLumping       = False
numericalFluxType = Advection_DiagonalUpwind_Diffusion_IIPG_exterior
shockCapturing    = None

multilevelNonlinearSolver = Newton
levelNonlinearSolver      = Newton
nonlinearSmoother         = NLJacobi
fullNewtonFlag            = True

tolFac          = 0.0
nl_atol_res     = 1.0e-4     # absolute Newton residual tol (SI molar fluxes)
maxNonlinearIts = 25 
maxLineSearches = 20
maxSolverFailures=1000

matrix                 = SparseMatrix
multilevelLinearSolver = KSP_petsc4py
levelLinearSolver      = KSP_petsc4py
linearSmoother         = None
linTolFac              = 1.0e-3
l_atol_res             = 1.0e-3     # KSP must actually resolve the Newton step

parallelPartitioningType = MeshParallelPartitioningTypes.node
