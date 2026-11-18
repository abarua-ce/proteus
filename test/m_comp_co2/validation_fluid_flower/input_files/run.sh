#!/bin/bash
# refFB_ve + Leverett p_d (E 14.74 / F 10 / G 6.74 Pa) + lower-left fault fill
# (flags 17-20: C|E in section 2, G|D in section 3).  Previous all-G fault run is
# in old_pdlev/.  64 ranks, proteus-1.9.x, same solver options as refFB_ve.
set -u
HERE=/home/abarua4/proteus/test/m_comp_co2/validation_fluid_flower/validation_FF_per_rock_pccap_refFB_uni19
BIN=/home/abarua4/miniforge3/envs/proteus-1.9.x/bin
cd "$HERE"
unset PYTHONPATH
exec "$BIN/mpiexec" -np 64 "$BIN/parun" -l 2 -P '-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist' flow_so.py > mpi_FF_refFB_uni19_np64.txt 2>&1 < /dev/null
