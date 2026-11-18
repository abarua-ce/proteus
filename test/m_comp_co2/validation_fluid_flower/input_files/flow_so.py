"""
Single-model driver for the MOOSE-like FluidFlower variant.

The only reason for this file is the output-time list: Proteus sets the FIRST
time step to the first output interval, so the default even spacing (T/nDTout
= 600 s) asks Newton to take injection from no gas to mobile gas in one 600 s
step.  An extra output at t = 1 s makes the first step 1 s, the way MOOSE's
Brine-CO2 Theis deck starts (IterationAdaptiveDT, dt = 1 s); the controller
then grows dt by dtNLgrowFactor (flow_n.py).
"""
from proteus.default_so import *

from flow_p import *
from flow_n import *

pnList = [("flow_p", "flow_n")]

systemStepControllerType = Sequential_MinModelStep
systemStepExact = True
name = "flow"

# 1 s first step, then the regular 600 s (T/nDTout) reporting cadence.
tnList = [0.0, 1.0] + [i * DT for i in range(1, nDTout + 1)]

archiveFlag   = ArchiveFlags.EVERY_USER_STEP
useOneMesh    = True
useOneArchive = True
