## Coupled manufactured solution (T3): L2 errors and observed orders at T

| scheme | N | E2(c) | order | E2(psi) | order | ranks | BC_CONS |
|---|---|---|---|---|---|---|---|
| low order | 10 | 1.856e-02 | -- | 1.965e-02 | -- | 1 | True |
| low order | 20 | 9.922e-03 | 0.90 | 1.155e-02 | 0.77 | 1 | True |
| low order | 40 | 4.951e-03 | 1.00 | 6.314e-03 | 0.87 | 1 | True |
| low order | 80 | 2.090e-03 | 1.24 | 3.315e-03 | 0.93 | 1 | True |
| low order | 160 | 8.741e-04 | 1.26 | 1.725e-03 | 0.94 | 1 | True |
| low order | 320 | 4.430e-04 | 0.98 | 8.742e-04 | 0.98 | 1 | True |
| FCT | 10 | 1.658e-02 | -- | 1.750e-02 | -- | 1 | True |
| FCT | 20 | 7.618e-03 | 1.12 | 8.910e-03 | 0.97 | 1 | True |
| FCT | 40 | 3.615e-03 | 1.08 | 3.859e-03 | 1.21 | 1 | True |
| FCT | 80 | 1.804e-03 | 1.00 | 1.468e-03 | 1.39 | 1 | True |
| FCT | 160 | 9.253e-04 | 0.96 | 5.157e-04 | 1.51 | 1 | True |
| FCT | 320 | 4.755e-04 | 0.96 | 1.819e-04 | 1.50 | 1 | True |
| FCT, dt/2 | 10 | 1.321e-02 | -- | 1.732e-02 | -- | 1 | True |
| FCT, dt/2 | 20 | 4.986e-03 | 1.41 | 8.797e-03 | 0.98 | 1 | True |
| FCT, dt/2 | 40 | 1.967e-03 | 1.34 | 3.764e-03 | 1.22 | 1 | True |
| FCT, dt/2 | 80 | 8.806e-04 | 1.16 | 1.372e-03 | 1.46 | 1 | True |
| FCT, dt/2 | 160 | 4.436e-04 | 0.99 | 4.406e-04 | 1.64 | 1 | True |
| FCT, dt/2 | 320 | 2.315e-04 | 0.94 | 1.325e-04 | 1.73 | 1 | True |

- order = log2(E_N / E_2N); h halves between rows
- dt/2: the same runs with half the time step
- runs: 2026-11-02, env tadr-check, serial. On the 1.9.1 tag (2f4579ad, BC_CONS=True decks, 2026-11-21) the low order and FCT runs at N = 40 and 80 give the same E2(c) and E2(psi) to every printed digit (rerun_2026-11-21_tag_bccons/mms); the other runs were not repeated on the tag
