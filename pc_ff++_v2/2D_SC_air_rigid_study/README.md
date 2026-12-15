# 2D sonic crystal with a complete band gap: rigid cylinders in air

> This folder is a **sonic crystal** (pressure waves in a fluid, book Chapter 4). The
> **phononic crystal** counterpart (elastic waves in a solid, Chapter 6) is in
> [`../2D_PC_steel_holes_study`](../2D_PC_steel_holes_study), which includes a LaTeX/PDF report.

A verified FreeFem++ study of the band gap of the **square lattice of rigid cylinders
in air, d/a = 0.85**. This is the design of Section 4.2.1 ("Rigid cylinders in air"),
Fig. 4.8 of V. Laude, *Phononic Crystals* (De Gruyter); the companion scripts of the
book are in the folders next to this one. One command runs all the computations and
then opens **one window with six tabs**: the summary, the model and mesh, the band
structure, the Bloch modes, the verification and the cross-checks.

![Summary tab](expected_output/0_summary.png)

## Why this design

Of the band-gap designs in the book, this one is the easiest and quickest to simulate:

| | |
|---|---|
| Physics | a **scalar** pressure field `p` (1 unknown per node; elastic designs have 2-3) |
| Mesh | only the **air** is meshed: the rigid cylinder is a hole with the natural condition ∂p/∂n = 0 |
| Size | 2 607 P2 degrees of freedom; 150 k-point eigen-solves take about 20 s |
| Band gap | wide and complete: **f·a = 159.2 – 229.9 m/s**, gap / mid-gap = **36.3 %** |
| References | the book's own data file `../2D_SC/bs2d_sc_sq_air_rigid.dat` and Miyashita's experiment (acrylic rods, a = 24 mm, r = 10.2 mm; measured gap 6.8 – 9.5 kHz) |

## Quick start

Requirements:
* **FreeFem++ ≥ 4.6 with ARPACK.** The standard installers include ARPACK. This study
  was tested with FreeFem++ 4.17 built from this repository.
* **Python 3 with numpy and matplotlib:** `python3 -m pip install -r requirements.txt`.
* **tkinter** for the tabbed window. It is included with Python on Windows and macOS;
  on Debian/Ubuntu run `sudo apt install python3-tk`.

```bash
cd pc_ff++_v2/2D_SC_air_rigid_study
python3 run_all.py
```

The five FreeFem++ scripts run in parallel, which takes about 20 s on 4 cores or about
70 s with `--serial`. When they finish, the result window opens. PNG copies of every tab
go to `results/figures/`, and the checklist goes to `results/summary.txt` and the console.

Useful options:

| option | effect |
|---|---|
| `--quick` | coarser and faster smoke test (k-path with 8 points per segment, fewer meshes) |
| `--serial` | run one FreeFem++ process at a time |
| `--plot-only` | do not recompute; re-open the window from existing `results/` |
| `--no-show` | compute and save the figures without opening a window |
| `--freefem PATH` | path to `FreeFem++` (or set the environment variable `FREEFEM`) |
| `--only band_structure,convergence` | run a subset of the scripts |

`python3 plot_results.py` re-plots existing results; `--no-show`, `--dpi` and `--figdir`
are available there too. Each `.edp` file can also be run alone from this folder, for
example `FreeFem++ -nw band_structure.edp -nnb 20 -nni 192`.

## What the window shows

| tab | content |
|---|---|
| **Summary** | the band gap in m/s, normalised a/λ and kHz for a = 24 mm; the PASS/WARN/FAIL checklist; the band diagram |
| **Model & mesh** | crystal and unit cell; FE mesh with boundary roles (periodic pairs, rigid wall); element-size map; mesh-quality histogram; mesh-property table (vertices, triangles, DOFs, non-zeros, h, angles, area and perimeter errors of the discretised circle, elements per wavelength); material and model table (air from `../constants/air.fluid`, the rigid-cylinder impedance check for acrylic and for steel from `../constants/steel.isolid`, equations, solver) |
| **Band structure** | bands along M–Γ–X–M with the complete gap shaded and the book's data overlaid; the measured gap; Brillouin zone and path; band-gap table compared with the book and the experiment |
| **Bloch modes** | Re p of bands 1–6 at the X and M points (compare with the bottom row of Fig. 4.8) |
| **Verification** | mesh convergence of both gap edges (P1/P2, uniform / cylinder-only / bulk-only refinement, Richardson reference); exact empty-lattice test; eigen-pair residuals and imaginary parts at every k-point; difference to the book's data; long-wavelength limit compared with homogenisation |
| **Cross-checks** | transmission through 8 rows of cylinders (an independent harmonic computation) next to the ΓX bands; energy balance; pressure maps in the pass band and in the gap; design map of the complete gap versus d/a |

## How the simulation is verified

| check | what it proves | result |
|---|---|---|
| ARPACK converged at all 150 k-points | the eigen-solver delivered every requested pair | 10 / 10 at every k |
| relative residual ‖(A−σM)x − (λ−σ)Mx‖ / (\|λ−σ\| ‖Mx‖) | each eigenpair solves the discrete problem | max 4.3e-10 |
| \|Im λ\| / \|λ\| | the lossless problem is Hermitian, so its spectrum must be real | max 2.3e-12 |
| one zero mode at Γ, no negative or spurious modes | the formulation is correct (a constant pressure is the only static mode) | \|f·a\| = 2e-5 m/s |
| gap edges at high-symmetry points | band 1 peaks at M and band 2 bottoms at X, so k-sampling adds no error | yes |
| **exact solution** (empty lattice, f·a = c\|k+G\|) | the Bloch-periodic code, units and solver are right | P1 order h^2.10, P2 order h^3.97 (theory 2 and 4) |
| **mesh convergence** with Richardson extrapolation | discretisation error of the gap edges at the production mesh | 0.015 % and 0.006 % |
| cylinder-only vs bulk-only refinement | where the error comes from: the polygonal circle, O(h²) | observed order 2.00 |
| book's data at the same 150 k-points | reproduces the book's computation | ≤ 0.20 % (bands 1–6), equal to the book mesh's own error |
| book Fig. 4.8 / experiment | agreement with the published gap and the measurement | 160–228 m/s drawn; a/λ 0.475–0.67 measured |
| long-wavelength limit vs quasi-static homogenisation | slope of band 1 matches an independent cell problem (c_eff = c/√α) | 266.614 m/s from both |
| transmission: \|R\|² + \|T\|² = 1 | the independent scattering model is accurate | max error 4.3e-6 |
| transmission stop band vs ΓX gap | an independent method finds the same gap | below −41 dB inside 98–230 m/s |

The finding that the circle discretisation dominates the error is why the production
mesh keeps the book's 20 points per cell side but uses 192 points on the cylinder (the
book uses 48). With 48 points the gap edges are off by 0.22 % and 0.11 %; with 192 the
error is 16 times smaller, for 2 607 DOFs.

## Model in brief

* Pressure waves in air: ∇·(ρ⁻¹∇p) + ω²B⁻¹p = 0 (book eq. 4.3). The air data come from
  `../constants/air.fluid`: ρ = 1.2041 kg/m³ and B = 1.42×10⁵ Pa, so c = 343.41 m/s.
* Rigid cylinders: the natural Neumann condition ∂p/∂n = 0. Air's impedance is so small
  that 99.95 % of the incident intensity is reflected by acrylic and 99.996 % by steel.
* Bloch-Floquet: p = p̃(x)·exp(i k·x) with p̃ periodic on the unit cell, using the weak
  form of book eq. 4.25 (same macros as `../2D_SC/band_air_rigid.edp`).
* P2 Lagrange elements on the unit-cell mesh from `CrystalMesh2D()`
  (`../functions/2DCrystalMesh.idp`). The k-path comes from `kvectors()` and the
  material from `Fluids()`.
* Eigenvalues come from ARPACK in shift-invert mode. The book's scripts use σ = 0, where
  the stiffness matrix is singular at Γ; here the shift is σ = −(2π · 5 m/s / a)².
  The reported eigenvalues are sorted and checked.
* Units follow the book (a in µm). Every frequency is given as the scale-free reduced
  frequency **f·a in m/s**. Divide by the lattice constant in metres to get Hz; for
  a = 24 mm the gap is 6.63 – 9.58 kHz.

## Files

| file | purpose |
|---|---|
| `run_all.py` | entry point: finds FreeFem++, runs the scripts, opens the result window |
| `plot_results.py` | figures, checklist and the tabbed window (Tk, then matplotlib windows, then the system image viewer) |
| `study_common.idp` | shared parameters, material loading, Bloch macros, argument parsing |
| `band_structure.edp` | band structure, Bloch modes, residuals, mesh and material info, homogenisation |
| `convergence.edp` | mesh-convergence study at Γ, X, M |
| `empty_lattice.edp` | test against the exact empty-lattice bands |
| `transmission.edp` | transmission through a finite slab (normal incidence) |
| `gap_map.edp` | complete band gaps versus d/a |
| `expected_output/` | the six tabs and `summary.txt` from the reference run (FreeFem++ 4.17), to compare against |
| `results/` | everything produced by a run (git-ignored) |

## Troubleshooting

* **"FreeFem++ was not found"**: put `FreeFem++` on the PATH, or pass `--freefem` or set `FREEFEM`.
* **No window opens**: tkinter is missing. Install `python3-tk`; the PNGs are still in
  `results/figures/` and the system viewer is used as a fallback.
* **A script FAILED**: its full output is in `results/logs/<script>.log`.
* **Slow runs**: `run_all.py` sets `OPENBLAS_NUM_THREADS=1` for FreeFem++, because a
  threaded BLAS slows these small sparse problems down a lot. Keep that setting if you
  run the scripts by hand.
