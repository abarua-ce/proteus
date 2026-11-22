## Coupled manufactured solution (T3): conservation and bounds

| scheme | N | solute MB error | fluid mass drift | c min | c max | in [0.2, 0.8] | ranks | BC_CONS |
|---|---|---|---|---|---|---|---|---|
| low order | 10 | 3.1e-18 | 0.0e+00 | 0.2000 | 0.7972 | yes | 1 | True |
| low order | 20 | 1.8e-18 | 0.0e+00 | 0.2000 | 0.7972 | yes | 1 | True |
| low order | 40 | 3.8e-19 | 0.0e+00 | 0.2000 | 0.7972 | yes | 1 | True |
| low order | 80 | 4.4e-20 | 0.0e+00 | 0.2000 | 0.7972 | yes | 1 | True |
| low order | 160 | 5.0e-20 | 0.0e+00 | 0.2000 | 0.7972 | yes | 1 | True |
| low order | 320 | 8.2e-20 | 0.0e+00 | 0.2000 | 0.7972 | yes | 1 | True |
| FCT | 10 | 5.4e-18 | 5.0e-17 | 0.2000 | 0.7972 | yes | 1 | True |
| FCT | 20 | 1.4e-18 | 2.2e-16 | 0.2000 | 0.7972 | yes | 1 | True |
| FCT | 40 | 8.5e-20 | 4.4e-16 | 0.2000 | 0.7972 | yes | 1 | True |
| FCT | 80 | 7.4e-19 | 9.9e-16 | 0.2000 | 0.7972 | yes | 1 | True |
| FCT | 160 | 2.0e-19 | 2.0e-15 | 0.2000 | 0.7972 | yes | 1 | True |
| FCT | 320 | 7.1e-20 | 4.1e-15 | 0.2000 | 0.7972 | yes | 1 | True |
| T1 (c = c0), FCT | 20 | 3.0e-19 | 1.9e-16 | 0.5000 | 0.5000 | max|c-c0| = 0.0e+00 | 1 | True |

- solute MB error: time-integrated solute created by the coupling / solute mass at T
- fluid mass drift: max over steps of |sum ML (M - m_flow)| / sum ML m_flow
- T1: constant concentration c0 = 0.5; the last column is max over the run of |c - c0|
- runs: 2026-11-02, env tadr-check, serial. On the 1.9.1 tag (2f4579ad, BC_CONS=True decks, 2026-11-21) the runs at N = 40 and 80 give the same c range; their solute MB errors (3.5e-19, 3.5e-20 low order; 4.7e-19, 4.1e-19 FCT) and drifts (4.6e-16, 1.1e-15 FCT) differ from the rows above only at round-off (rerun_2026-11-21_tag_bccons/mms); the other runs were not repeated on the tag
