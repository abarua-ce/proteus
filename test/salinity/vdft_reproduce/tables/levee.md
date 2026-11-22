## Levee, density and non-density: conservation and bounds

| run | steps | solute MB error | fluid mass drift | interior fluid residual | u min | u max | in [0, 0.7] | ranks | BC_CONS |
|---|---|---|---|---|---|---|---|---|---|
| density | 2905 | 3.9e-19 | 0.0e+00 | -- | -3.9e-173 | 0.700000 | yes | 4 | True |
| non-density | 985 | 6.1e-20 | 0.0e+00 | -- | -2.5e-174 | 0.700000 | yes | 4 | True |
| density | 2916 | 8.6e-20 | 0.0e+00 | -- | -1.8e-182 | 0.700000 | yes | 4 | False |
| non-density | 985 | 5.5e-20 | 0.0e+00 | -- | -1.2e-208 | 0.700000 | yes | 4 | False |

- solute MB error: time-integrated solute created by the coupling / solute mass at T
- fluid mass drift: max over steps of |sum ML (M - m_flow)| / sum ML m_flow
- interior fluid residual: max |B_interior|/dt (Newton residual); -- = not logged in this run
- 1.9.1 tag (2f4579ad), env proteus-1.9.1, ceds-model, 2026-11-21, 4 ranks: BC_CONS=True rows from the #335 decks (rerun_2026-11-21_tag_bccons/levee_run2; a second identical run took 2904 / 985 steps, the 4-rank partition differs from run to run); BC_CONS=False rows from the unmodified tag decks (rerun_2026-11-21_tag_bccons/levee_bccons_off), the setting of the 2026-11-11 run behind the draft's Tables 3 and 10
