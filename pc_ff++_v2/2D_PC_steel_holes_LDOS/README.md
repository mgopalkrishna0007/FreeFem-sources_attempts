# LDOS and acoustic Purcell factor of a point emitter in the 2D phononic crystal (holes in steel)

FreeFem++ implementation of the **oscillating point force / point force dipole** of the LDOS notes
(`LDOS_work/`, revision 8) for the crystal of the band-gap study `../2D_PC_steel_holes_study`
(square lattice of holes in steel, d/a = 0.8333, complete in-plane gap f·a = 1973–2168 m/s).
It computes the local density of states (LDOS) at any point of the crystal, for displacement
coupling and for strain coupling (SiV operator), compares it with bulk steel and gives the
broadband acoustic Purcell factor `F = n_crystal / n_bulk`, i.e. `T1_local = T1_bulk / F` for the
single-phonon channel. No relaxometry (absolute T1) is done.

| | |
|---|---|
| **Report (PDF)** | [`report/report.pdf`](report/report.pdf): theory used, walk-through of the implementation, results, every numerical check, limitations |
| **Run everything** | `python3 run_all.py --report` (resumable; about 3 h on 4 cores) |

## Key results (reference run; all 39 automated checks pass)

| question | answer |
|---|---|
| in-plane gap (k_z = 0), infinite crystal | F = 0 at every site in 1973–2168 m/s (line emitter / 2D model) |
| near a hole surface vs the node, SiV strain, just below the gap (1600–1950 m/s) | F = 0.76 (0.0025a from the wall) vs 0.078 (node): T1 10× longer at the node |
| displacement vs strain LDOS at the same point | differ by up to 10× (e.g. node, 1600–1950 m/s: F_u = 0.98, F_SiV = 0.078) |
| low-frequency limit | F_u → 5.52 at every site = homogenisation limit of the band-gap report (agreement 1.2 %) |
| **point emitter** (k_z integrated) in the gap window | **no protection**: F = 1.4–3.0 (displacement), 0.90–6.3 (SiV) — waves along the holes fill the gap |
| finite crystal (8 rows in steel), 2070 m/s, node line | F_SiV: 1.85 at the crystal surface → 0.62 (1 row) → 0.14 (2 rows) → 0.018 (centre); decay rate at k_y ≈ 0 = complex band structure (within 6 %) |

Processed results (CSV spectra of F for every site, JSON summaries, figures) are in
[`expected_output/`](expected_output/).

## What is computed

* **Infinite crystal, in-plane waves (k_z = 0)** — the 2D LDOS that belongs to the band structure of the
  band-gap study: spectra and window averages of F at 23 sites (distance series from the hole surface
  towards the web and towards the node, symmetry partners), maps of F over the cell.
* **Point emitter in 3D** — the crystal is invariant along the hole axis, so a point emitter also
  radiates with k_z ≠ 0: the LDOS is integrated over k_z (linear tetrahedra). The in-plane
  "complete" gap does **not** give a complete gap for a point emitter.
* **Finite crystal** — 8 rows of holes embedded in bulk steel with PML: LDOS versus depth below the
  crystal surface, in and out of the gap.
* **Two routes** for the same LDOS (notes, Steps 8–24): the frequency-domain point force / force dipole
  (`ldos_forced.edp`, `ldos_finite.edp`) and the eigenmode sum (`ldos_eigen.edp`), shown to agree.

## Files

| file | purpose |
|---|---|
| `ldos_common.idp` | geometry, steel, Bloch macros with k_z, conventions, plain-cell option |
| `ldos_eigen.edp` | eigenmode route: mass-normalised (and re-orthonormalised) Bloch modes on a uniform k-grid, displacement + strain tensor at sites, maps |
| `ldos_forced.edp` | frequency-domain route in the Floquet cell: oscillating point force, exact point force dipole, finite-offset force couples (COMSOL recipe); complex frequency ω+iε, ε/2 |
| `ldos_finite.edp` | finite crystal in bulk steel with PML, point force and dipole vs depth, k_y average |
| `export_dense.edp`, `check_dense.py` | exact identity test: direct dipole solve = complete mode sum (≈5e-12) |
| `cbs_steel.edp` | complex band structure (adapted from the book's `2D_PC_CBS/cbs.edp`): evanescent decay constants for the finite-crystal check |
| `ldos_post.py` | library: operators (reuses `LDOS_work/LDOS_v8_code/code/comsol_postprocess.py`), zone unfolding, triangle (2D) and tetrahedron (3D) integration, Gaussian / complex-frequency lines, 2D and 3D bulk LDOS |
| `analyze.py` | all figures, tables, numbers and automated checks of the report |
| `make_inputs.py` | site lists, strain operators, frequency lists |
| `run_all.py` | parallel, resumable job runner → analysis → report |
| `report/` | `report.tex`, `sections/`, `generated/` (written by `analyze.py`), `report.pdf` |
| `expected_output/` | processed results of the reference run (CSV/JSON/NPZ/PNG) |
| `results/`, `logs/` | raw outputs of a run (git-ignored; ~450 MB) |

## Quick start

Requirements: FreeFem++ ≥ 4.6 with ARPACK and UMFPACK (tested: 4.17 built from this repository with
`./configure --without-mpi --disable-download`), Python 3 with numpy, scipy, pandas, matplotlib;
LaTeX for the PDF.

```bash
cd pc_ff++_v2/2D_PC_steel_holes_LDOS
python3 run_all.py --report               # everything (or --groups prod2d forced dense ...)
python3 run_all.py --quick                # smoke test on small grids
python3 run_all.py --analyze-only --report
```

LDOS at your own point: add `name x y` (cell centred on the hole, a = 1) to a site file and run

```bash
FreeFem++ -nw ldos_eigen.edp -nk 64 -zone half -kz 0 -nev 16 -famax 4600 -sites my_sites.txt -tag mine -out results/mine
```

then in Python

```python
import numpy as np, ldos_post as lp
D = lp.EigData("results/mine", "mine"); nb = D.nbands_below(3700)
E, W = D.grid("my_site", "SiV", nb, top=lp.fa2w(3420))      # ux uy uz u SiV SiVx SiVy SiVavg trace
edges = lp.fa2w(np.arange(5, 3401, 5.0)); w = 0.5 * (edges[1:] + edges[:-1])
F = (lp.tri_matrix(E, edges) @ W.ravel()) / lp.bulk2d(w, "SiV")   # T1_local = T1_bulk / F
```

The forced (oscillating dipole) route for the same site:
`FreeFem++ -nw ldos_forced.edp -nk 16 -freqs freqs_forced.txt -eps 20 -sites my_sites.txt -tag mine -out results/mine`,
then `lp.forced_ldos(lp.load_forced("results/mine", "mine")[0])` (column `n_extrap` = 2n(ε/2) − n(ε)).

## Main caveats (details in the report, Sec. 9)

* Steel, not diamond: the SiV operator is used as a representative strain coupling.
* z-invariant crystal: k_z = 0 results are for a line emitter / the 2D model. For a point emitter the
  2D "complete" gap gives no protection (k_z integral, computed on coarser grids). Membranes (slabs),
  where a complete gap for a point emitter can exist, are not modelled.
* Finite crystal: one termination, 8 rows, k_z = 0, five frequencies; pass-band values ±20–30 %
  (k_y quadrature), in-gap values accurate.
* ARPACK returns non-orthogonal vectors inside degenerate eigenspaces: `ldos_eigen.edp` re-orthonormalises
  them (required for correct mode sums).
* The frequency-domain dipole route needs the ε-extrapolation 2n(ε/2) − n(ε): its raw in-gap value is a
  damping artefact (notes, Step 11).
