# Provenance of the 1.9.1-tag reruns (2026-11-21, ceds-model)

Every run here used the conda env `proteus-1.9.1`, built from the 1.9.1 tag (`2f4579ad`): linux-64, py3.13
(locked environment), sdist install. Each subfolder holds that run's `provenance.txt` and `source.diff`, as its `run.sh` wrote them.
Every `source.diff` is empty: the `proteus/` source was the tag, unchanged. The runs went one at a time.

BC_CONS is set in the decks, not the build. `decks_bc_cons_true.diff` is the #335 change (`BC_CONS=True` in the seven
flow decks) applied to the tag's decks for the BC_CONS=True runs. The BC_CONS=False runs used the tag's decks
unchanged, so Richards took its default `BC_CONS=False`. The tag's `elder/run.sh` does not record `ELDER_*` in
`provenance.txt`, so the three Elder refinement runs also have an `elder_options.txt`.

| Folder | Case | BC_CONS | Ranks | Result |
|---|---|---|---|---|
| `zalesak_ref4/{low,fct}` | Zalesak ref 4 | (no flow model) | 1 | L1 9.6323e-2 / 5.3443e-2 |
| `zalesak/fct` | Zalesak ref 5, FCT | (no flow model) | 1 | mass change -7.3766e-6, u max 0.938198, L1 3.8885e-2 |
| `zalesak_ref5_np32/{low,fct}` | Zalesak ref 5 | (no flow model) | 32 | L1 7.8379e-2 / 3.8854e-2; wall 612 / 525 s |
| `mms/a_T3_fct{0,1}_N{40,80}` | manufactured solution T3, low order and FCT, N = 40 and 80 | True | 1 | E2(c), E2(psi) as in Table 5 |
| `henry/{fct,lo}` | Henry | True | 4 | 3094 / 2921 steps; L2 3.549e-2 / 3.482e-2, Linf 0.393 / 0.466 |
| `elder` | Elder, adaptive step | True | 64 | 816 steps, 2689 transport Newton |
| `elder_tables/run_dt7p6` | Elder, fixed dt = 7.609375 d | True | 64 | 966 steps |
| `elder_tables/run_dt3p8` | Elder, fixed dt = 3.8046875 d | True | 64 | 1930 steps |
| `elder_tables/run_coarse` | Elder, 301 x 76 mesh | True | 64 | 816 steps, 2339 transport Newton |
| `run_uhd` | UHD level 4, FCT | True | 64 | 2021 steps; c = 0.7 depths of tab:uhd_depth |
| `run_uhd_lo` | UHD level 4, low order | True | 64 | 2021 steps |
| `uhd_l0/<run>` | Table 17, velocity-based rows (UHD level 0) | True | 1 | totals 1.81, 2.11, 2.28, 0.73 % |
| `uhd_l0_bccons_off/<run>` | Table 17, velocity-based rows (UHD level 0) | False | 1 | totals 4.30, 4.43, 4.76, 3.09 % |
| `bioswale` | bioswale, seepage on, density on | True | 2 | 443 steps, 2609 flow Newton |
| `bioswale_bccons_off` | bioswale, seepage on, density on | False | 2 | 443 steps, 2613 flow Newton |
| `levee/{density,non_density}` | levee, run 1 | True | 4 | 2904 / 985 steps |
| `levee_run2/{density,non_density}` | levee, run 2 | True | 4 | 2905 / 985 steps |
| `levee_bccons_off/{density,non_density}` | levee | False | 4 | 2916 / 985 steps |

The `<run>` folders are `velocity_eos_co0.5`, `velocity_eos_co0.25`, `velocity_lagged` and
`velocity_lagged_flowfct_off`. Runs on more than one rank are not reproducible to the last digit: the mesh
partition differs from run to run, which moves the levee count by one step (2904 / 2905) and the 32-rank Zalesak FCT
L1 in the 4th digit. The full run directories (h5, logs) are on ceds-model in
`vdft_reproduce/rerun_2026-11-21_tag_bccons/`.
