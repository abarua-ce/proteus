## Henry problem: conservation, bounds and error against the semi-analytical solution

| run | steps | solute MB error | fluid mass drift | interior fluid residual | u min | u max | in [0, 1] | L2 error | Linf error | ranks | BC_CONS |
|---|---|---|---|---|---|---|---|---|---|---|---|
| FCT | 3094 | 5.5e-18 | 0.0e+00 | -- | 0.0e+00 | 0.998243 | yes | 2.761e-02 | 3.929e-01 | 4 | True |
| low order | 2921 | 2.4e-18 | 0.0e+00 | -- | 0.0e+00 | 0.998118 | yes | 2.785e-02 | 4.661e-01 | 4 | True |

- solute MB error: time-integrated solute created by the coupling / solute mass at T
- fluid mass drift: max over steps of |sum ML (M - m_flow)| / sum ML m_flow
- interior fluid residual: max |B_interior|/dt (Newton residual); -- = not logged in this run
- L2, Linf: nodal error against the semi-analytical solution (Zidane et al. 2012)
- 1.9.1 tag (2f4579ad), env proteus-1.9.1, BC_CONS=True decks, ceds-model, 2026-11-21, 4 ranks (rerun_2026-11-21_tag_bccons/henry)
