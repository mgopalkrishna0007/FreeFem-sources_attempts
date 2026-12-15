# 2D phononic crystal with a complete band gap: holes in steel

A verified FreeFem++ study of the band gap of a **phononic crystal**: bulk elastic waves
in a square lattice of cylindrical holes drilled in steel, with d/a = 0.8333 and filling
fraction 0.54. This is the design of Section 6.2.3 ("Solid-void composition"), Fig. 6.12
of V. Laude, *Phononic Crystals* (De Gruyter). The book's results are used as
benchmarks.

| | |
|---|---|
| **Report (PDF)** | [`report/report.pdf`](report/report.pdf): model, mesh, results, benchmarks, verification |
| **Result window** | `python3 run_all.py` opens one window with six tabs |

![Summary tab](expected_output/0_summary.png)

## Sonic crystal or phononic crystal?

The neighbouring folder `../2D_SC_air_rigid_study` treats rigid cylinders in *air*. The
book calls this a **sonic crystal** (Part I, Ch. 4): pressure waves in a fluid, with a
single scalar unknown `p`. This folder treats a **phononic crystal** (Part II, Ch. 6):
elastic waves in a solid, with the displacement vector `u = (u1, u2, u3)`, longitudinal
and shear polarizations, and the elastic tensor `c_ijkl` of steel. Among the book's
phononic crystals with a complete gap, the solid–void square lattice is the quickest to
simulate: one isotropic solid, and only the steel is meshed because the holes are traction
free.

## Results

| quantity | this work | mesh-converged (Richardson) | book data file | book Fig. 6.12 |
|---|---|---|---|---|
| in-plane gap (bands 3–4), f·a in m/s | 1973.36 – 2442.09 | 1972.23 – 2441.60 | 1982.55 – 2446.34 | 1986 – 2447 |
| out-of-plane gap (bands 1–2) | 1566.96 – 2168.04 | 1566.61 – 2168.26 | 1569.65 – 2166.23 | 1575 – 2166 |
| **complete gap, all polarizations** | **1973.36 – 2168.04 (9.40 %)** | 1972.23 – 2168.26 (9.47 %) | 1982.55 – 2166.23 (8.85 %) | 1986 – 2166 |

Frequencies are scale free (f·a in m/s). For example, with a = 1 mm the complete gap is
1.973 – 2.168 MHz.

Polarization contents at X (book Fig. 6.12(b) prints 0.01/0.99, 0.29/0.71, 1.00/0.00,
0.90/0.10). This study gives 0.008/0.992, 0.295/0.705, 0.998/0.002 and 0.903/0.097.

## Quick start

Requirements: **FreeFem++ ≥ 4.6 with ARPACK** (tested with 4.17 built from this
repository), **Python 3 with numpy and matplotlib** (`pip install -r requirements.txt`),
and **tkinter** for the result window (`sudo apt install python3-tk` on Ubuntu). LaTeX
(`pdflatex` or `latexmk`) is needed only to rebuild the PDF.

```bash
cd pc_ff++_v2/2D_PC_steel_holes_study
python3 run_all.py
```

The seven FreeFem++ jobs run in parallel and take about 100 s on 4 cores. Then the result
window opens; PNGs are saved in `results/figures/` and the checklist in
`results/summary.txt`.

| option | effect |
|---|---|
| `--report` | also rebuild `report/report.pdf` (or run `python3 report/make_report.py`) |
| `--quick` | coarse smoke test (8 k-points per segment, fewer meshes) |
| `--serial` | one FreeFem++ process at a time (about 4–5 min) |
| `--plot-only` | re-open the window from existing results |
| `--no-show` | compute and save figures, no window |
| `--freefem PATH` | path to the FreeFem++ executable (or set `FREEFEM`) |

## What is computed (FreeFem++ scripts)

| script | content |
|---|---|
| `pc_common.idp` | geometry, steel from `../constants/steel.const` via `LoadMaterial()`, Bloch strain/stress macros of eq. 6.38, eigen-solver shift |
| `band_structure.edp` | 3-component P2 Bloch eigenproblem along ΓX, ΓM and XM (50 k-points each, same as the book data); polarization p1, p2, p3 (eq. 6.41); residuals; Bloch modes at X and M |
| `cell_info.edp` | mesh and material data; elastic homogenisation (effective C^H) vs acoustic-band slopes; decoupling check (coupled spectrum = in-plane ∪ out-of-plane) |
| `convergence.edp` | 25 meshes: P1/P2 uniform, hole-only and bulk-only refinement, Richardson reference |
| `empty_lattice.edp` | homogeneous steel: comparison with the exact spectrum c_L·\|k+G\|, c_T·\|k+G\| (×2) |
| `transmission_sh.edp` | SH-wave transmission through 8 rows of holes (an independent harmonic computation) |

## Benchmarks and checks (17, all passing in the reference run)

* **Book benchmarks**
  * the data file `../2D_PC/bs2d_pc_sq_steel_void.dat` at the same 150 k-points: within
    0.69 % (in-plane) and 0.17 % (out-of-plane), which is the error of the book's coarser mesh;
  * the gap limits of Fig. 6.12 (within 0.7 %);
  * the polarization contents of Fig. 6.12(b) (within 0.005).
* **Discretisation error** of the four gap edges on the production mesh: ≤ 0.058 %
  (the book's mesh: up to 0.52 %). The error comes from the polygonal hole and decreases
  as O(h²), which is why the hole boundary has 144 points instead of the book's 48.
* **Exact solution** (elastic empty lattice): convergence orders 2.19 (P1) and 3.87 (P2),
  against 2 and 4 in theory.
* **Long-wavelength limit**: the slopes of the 3 acoustic bands in 2 directions match the
  homogenised velocities to 2.5e-7.
* **Solver checks**: residuals ≤ 6e-9, a real spectrum (|Im λ|/|λ| ≤ 5e-11), exactly
  three rigid-body modes at Γ, pure polarizations (mixing ≤ 1e-21), and a coupled
  spectrum that equals the separately solved in-plane and out-of-plane spectra to 2e-9 m/s.
* **SH transmission**: energy conserved to 1.5e-5, and a stop band that coincides with the
  out-of-plane ΓX gap.

## Files

| path | purpose |
|---|---|
| `run_all.py` | entry point: runs the scripts in parallel, builds the plots and optionally the report |
| `plot_results.py` | result window, figures, benchmark checklist |
| `report/report.tex`, `report/make_report.py` | LaTeX report; `make_report.py` regenerates `report/generated/` (figures and numbers) and compiles |
| `report/report.pdf` | compiled report of the reference run |
| `expected_output/` | the six tabs and `summary.txt` of the reference run (FreeFem++ 4.17), to compare against |
| `results/` | output of a run (git-ignored) |

## Troubleshooting

* **No window**: tkinter is missing (`sudo apt install python3-tk`). The PNGs are still
  in `results/figures/`.
* **A script failed**: see `results/logs/<job>.log`.
* **Slow**: the runner sets `OPENBLAS_NUM_THREADS=1`, because threaded BLAS slows these
  small sparse problems down a lot. Keep that setting if you run the `.edp` files by hand,
  for example `FreeFem++ -nw band_structure.edp -dir GX`.
