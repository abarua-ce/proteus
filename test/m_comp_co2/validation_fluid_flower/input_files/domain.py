from proteus import *
from proteus.default_p import *
from proteus.richards import Richards
import numpy as np

nd = 2

regularGrid=False
domain = Domain.PlanarStraightLineGraphDomain()
boundaries = [f'marker_{i}' for i in range(1, 17)]
boundaryTags=dict([(key,i+1) for (i,key) in enumerate(boundaries)])
vertices= np.loadtxt('updated_points_new.txt').tolist()
vertexFlags = []
marker= np.loadtxt('vertexFlags_new.txt', dtype=int).tolist()
for value in marker:
    formatted_value = f"marker_{value}"
    vertexFlags.append(boundaryTags[formatted_value])

segments=np.loadtxt('segments2_new.txt', dtype=int).tolist()

segmentFlags = []
flags_segments= np.loadtxt('segmentsFlags_2_new.txt', dtype=int).tolist()

for value in flags_segments:
    marker_number= int(value)
    formatted_value = f"marker_{marker_number}"
    segmentFlags.append(boundaryTags[formatted_value])
regions= [[0.8,1.4], #1
          [0.8,1.15], #2
           [0.6,1.0],[1.2,0.9],[1.7,1.0], #3
           [0.4,0.9],[1.1,0.8],[2.2,0.95], #4
           [0.5,0.85],[1.2,0.75],[1.7,0.9], #5
           [0.42,0.75],[1.20,0.65],[1.62,0.75], #6
           [2.61,0.70], #7
           [0.18,0.55],[0.60,0.60], #8
           [0.30,0.65], #9
           [0.21,0.60],[0.60,0.65], #10
           [0.15,0.35],[0.60,0.45], #11
           [0.15,0.20],[0.81,0.25], #12
           [1.83,0.05], #13
           [0.33,0.15],[0.468,0.60], #14 (fault sections 1 and 4)
           [0.96,0.90], #15
           [1.44,0.85], #16
           # Lower-left fault fill per the benchmark sketch (11-17): the fault is cut at the
           # layer contacts (points 101-233, 89-229, 224-90) and split along its centre line.
           # Section 2 (lower ESF on the left): C (left, faces ESF) | E (right, faces F).
           # Section 3 (lower ESF on the right): G (left, faces the E block) | D (right, faces ESF).
           [0.382,0.33], #17 C strip
           [0.398,0.33], #18 E strip
           [0.421,0.47], #19 G strip
           [0.439,0.47], #20 D strip
           ]
regionFlags=[1,
            2,
             3,3,3,
             4,4,4,
             5,5,5,
             6,6,6,
             7,
             8,8,
             9,
             10,10,
             11,11,
             12,12,
             13,
             14,14,
             15,16,
             17,18,19,20]

# Per-region maximum triangle area (Triangle: area <= 0.5 h^2).  The port-1
# compartment (F sand under the lower ESF seal, seed [0.81,0.25]) holds the rising
# plume, the dome pool and the spill path to the lower-left fault; it is refined to
# h = 0.01 because coarse grids smear the gas-water contact and over-dissolve
# (Flemisch et al. 2024 sec. 6); 1.2-1.4 cm is the CSIRO / Delft cell size
# (Table 2), and CSIRO's Box B was the closest to the experiment.
target_h   = 0.02
target_h_F = 0.01
regionConstraints = [0.5 * target_h ** 2] * len(regions)
regionConstraints[regions.index([0.81, 0.25])] = 0.5 * target_h_F ** 2
# The spilled gas path into Box B is refined to the same h: the lower-left fault
# (flag 14), the C/D/E bands at its top (flags 8, 9, 10) and the F/E/D/C layers left
# of the sealed fault up to the upper ESF (flags 6, 5, 4, 3).  On the h = 0.02 mesh
# the rising gas stream is >= 2 cells (~4 cm) wide and each cell's brine is
# equilibrated as gas enters, so ~1 g of CO2 is dissolved per metre of rise.
for seed in ([0.33, 0.15], [0.468, 0.60], [0.18, 0.55], [0.6, 0.6], [0.3, 0.65], [0.21, 0.6],
             [0.6, 0.65], [0.42, 0.75], [0.5, 0.85], [0.4, 0.9], [0.6, 1.0]):
    regionConstraints[regions.index(seed)] = 0.5 * target_h_F ** 2
# The fault strips are ~1.6-1.7 cm wide: h = 0.005 gives ~3 cells across each.
target_h_S = 0.005
for seed in ([0.382, 0.33], [0.398, 0.33], [0.421, 0.47], [0.439, 0.47]):
    regionConstraints[regions.index(seed)] = 0.5 * target_h_S ** 2

domain = Domain.PlanarStraightLineGraphDomain(vertices= vertices,
                                              vertexFlags=vertexFlags,
                                              segments=segments,
                                              segmentFlags=segmentFlags,
                                              regions = regions,
                                              regionFlags = regionFlags,
                                              regionConstraints = regionConstraints,)
                                               #holes= holes)


#dplt.plot_pslg_domain(polygon)


#if not regularGrid:
#    domain.writePoly('CCS')
#    domain = Domain.PlanarStraightLineGraphDomain('CCS')

domain.writePoly('CCS')
    
#domain.polyfile="CCS"
#domain.polyfile="ImageToStl.com_fflower-tc_n"
analyticalSolution = None

femSpaces = {0: C0_AffineLinearOnSimplexWithNodalBasis,}
elementQuadrature = SimplexLobattoQuadrature(nd, 1)
elementBoundaryQuadrature = SimplexLobattoQuadrature(nd - 1, 1)

                                                     
nnx=81
nny=81
nLevels = 1
triangleFlag = 0 
#G=[2.799999952316284,1.4950000047683716] 
#triangleOptions="pADnq34.ea%f"% (0.5*(G[0]/(nnx-1))**2,) 
# 'a' without a number: Triangle takes the per-region areas from the .poly regions.
triangleOptions = "pAq30Dena"
