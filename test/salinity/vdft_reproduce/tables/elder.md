## Elder problem (20 years): conservation and bounds

| run | steps | solute MB error | fluid mass drift | interior fluid residual | u min | u max | in [0, 1] | ranks | BC_CONS |
|---|---|---|---|---|---|---|---|---|---|
| FCT | 816 | 6.0e-21 | 0.0e+00 | 5.0e-14 | -1.8e-70 | 1.000000 | yes | 64 | True |

- solute MB error: time-integrated solute created by the coupling / solute mass at T
- fluid mass drift: max over steps of |sum ML (M - m_flow)| / sum ML m_flow
- interior fluid residual: max |B_interior|/dt (Newton residual); -- = not logged in this run
- 1.9.1 tag (2f4579ad), env proteus-1.9.1, BC_CONS=True decks, ceds-model, 2026-11-21, 64 ranks (rerun_2026-11-21_tag_bccons/elder)
