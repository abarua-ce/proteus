## Zalesak's disk after one revolution

| run | solute mass change | u min at T | u max at T | in [0, 1], all frames | L1 error | ranks |
|---|---|---|---|---|---|---|
| ref 4, low order | -2.6e-02 | 1.9e-34 | 0.560530 | yes | 9.6323e-02 | 1 |
| ref 4, FCT | -2.6e-04 | -5.2e-19 | 0.816061 | yes | 5.3443e-02 | 1 |
| ref 5, low order | -5.9e-03 | 3.4e-65 | 0.665860 | yes | 7.8379e-02 | 32 |
| ref 5, FCT | -7.4e-06 | -7.3e-19 | 0.938198 | yes | 3.8885e-02 | 1 |
| ref 5, FCT, 32 ranks | -7.4e-06 | -7.3e-19 | 0.938194 | yes | 3.8854e-02 | 32 |

- solute mass change: sum(ML u) at T / at t = 0 - 1, including what leaves through the weakly imposed u = 0 boundary
- L1 error against the exact solution (the initial condition)
- 1.9.1 tag (2f4579ad), env proteus-1.9.1, ceds-model, 2026-11-21 (rerun_2026-11-21_tag_bccons): ref 4 serial (zalesak_ref4), ref 5 FCT serial (zalesak/fct), ref 5 low order and FCT on 32 ranks (zalesak_ref5_np32; wall 612 s low order, 525 s FCT)
- the low-order solution does not depend on the partition; the limited one does (4th digit of L1: serial 3.8885e-02, 32 ranks 3.8854e-02 here and 3.8864e-02 in the 2026-11-11 run of the manuscript's Table 3)
