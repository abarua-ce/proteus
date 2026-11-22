## Simmons UHD, level 0 (48 min): solute created by the velocity-based coupling (% of the final solute mass)

| coupling | steps | flux | storage | total | c in [0, 1] | ranks | BC_CONS |
|---|---|---|---|---|---|---|---|
| velocity-based, Co = 0.5 | 432 | -2.42 | 6.72 | 4.30 | yes | 1 | False |
| velocity-based, Co = 0.25 | 831 | -2.19 | 6.62 | 4.43 | yes | 1 | False |
| velocity-based, lagged density | 432 | 4.76 | 0.00 | 4.76 | yes | 1 | False |
| velocity-based, lagged density, flow limiter off | 432 | 3.09 | 0.00 | 3.09 | yes | 1 | False |
| velocity-based, Co = 0.5 | 432 | -4.88 | 6.69 | 1.81 | yes | 1 | True |
| velocity-based, Co = 0.25 | 831 | -4.48 | 6.59 | 2.11 | yes | 1 | True |
| velocity-based, lagged density | 432 | 2.28 | 0.00 | 2.28 | yes | 1 | True |
| velocity-based, lagged density, flow limiter off | 432 | 0.73 | 0.00 | 0.73 | yes | 1 | True |

- flux, storage, total: last [TADR-CONT2] INT line (flux mismatch, storage jump, their sum) / final solute mass sum(ML M u), in %
- BC_CONS=False: transport advects with the pointwise Galerkin Darcy velocity, also at the boundary, as Sec. 3.8 describes (the manuscript's Table 17); BC_CONS=True replaces its boundary normal component with the flux the flow scheme applied
- 1.9.1 tag (2f4579ad), env proteus-1.9.1, ceds-model, 2026-11-21, serial (rerun_2026-11-21_tag_bccons/uhd_l0_bccons_off, unmodified tag decks; uhd_l0, BC_CONS=True decks)
- compatible coupling (reconstructed flux): not rerun on the tag; -5e-17 % in the 2026-11-11 run, and BC_CONS does not affect it
