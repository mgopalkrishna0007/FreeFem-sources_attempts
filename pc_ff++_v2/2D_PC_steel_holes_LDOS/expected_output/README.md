# Processed results of the reference run (FreeFem++ 4.17, 4 cores)

Written by `analyze.py` into `results/analysis/` and copied here so that the numbers can be used without
re-running the FreeFem++ jobs (about 3 h on 4 cores). Frequencies are f·a in m/s (scale free).

| file | content |
|---|---|
| `F_2d_sites.csv` | Purcell factor F(f·a) = n/n_bulk, in-plane propagation (k_z = 0), every site (`sites_cell.txt`) and operator (u, ux, uy, uz, SiV, SiVavg, trace); 5 m/s bins, linear triangle method, 64×64 zone grid |
| `F_3d_sites.csv` | same for a point emitter (k_z integrated, linear tetrahedra), 20 m/s bins, sites of `sites_3d.txt` |
| `F_finite_sites.csv` | finite crystal (8 rows in steel, PML): F along the node/web lines (`sites_finite.txt`) at 1400, 1750, 2070, 2300, 2900 m/s |
| `ldos2d.npz`, `ldos3d.npz`, `maps2d.npz` | the same spectra as arrays (absolute LDOS in FreeFem++ internal units, bulk references), and the window maps |
| `summary_*.json` | per-section numbers (window averages, convergence data, fits) |
| `checks.json` | the automated checks (39/39 pass in the reference run) |
| `numbers.json` | every number quoted in the report |
| `*.png` | the report figures (bitmap previews) |

Use `T1_local / T1_bulk = 1 / F` for the single-phonon channel at the emitter frequency.
