## Bioswale, bio2d set-up (T = 0.5 d): conservation and bounds

| run | steps | solute MB error | fluid mass drift | interior fluid residual | u min | u max | in [0, 1] | ranks | BC_CONS |
|---|---|---|---|---|---|---|---|---|---|
| FCT | 443 | 9.9e-19 | 2.7e-11 | -- | 0.0e+00 | 1.000000 | yes | 2 | True |

- solute MB error: time-integrated solute created by the coupling / solute mass at T
- fluid mass drift: max over steps of |sum ML (M - m_flow)| / sum ML m_flow
- interior fluid residual: max |B_interior|/dt (Newton residual); -- = not logged in this run
- 1.9.1 tag (2f4579ad), env proteus-1.9.1, BC_CONS=True decks, ceds-model, 2026-11-21, seepage face on the drain wall and density coupling on (run.sh defaults), 2 ranks (rerun_2026-11-21_tag_bccons/bioswale); on 2 ranks the step count moves by one with the partition (442 or 443)
