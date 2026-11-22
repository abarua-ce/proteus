## Levee, density and non-density: conservation and bounds

| run | steps | solute MB error | fluid mass drift | interior fluid residual | u min | u max | in [0, 0.7] | ranks | BC_CONS |
|---|---|---|---|---|---|---|---|---|---|
| density | 2905 | 3.9e-19 | 0.0e+00 | -- | -3.9e-173 | 0.700000 | yes | 4 | True |
| non-density | 985 | 6.1e-20 | 0.0e+00 | -- | -2.5e-174 | 0.700000 | yes | 4 | True |

- solute MB error: time-integrated solute created by the coupling / solute mass at T
- fluid mass drift: max over steps of |sum ML (M - m_flow)| / sum ML m_flow
- interior fluid residual: max |B_interior|/dt (Newton residual); -- = not logged in this run
- 1.9.1 tag (2f4579ad), env proteus-1.9.1, BC_CONS=True decks, ceds-model, 2026-11-21, 4 ranks (rerun_2026-11-21_tag_bccons/levee_run2); a second identical run took 2904 / 985 steps (the 4-rank partition differs from run to run); BC_CONS=False gives 2916 / 985
