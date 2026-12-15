LDOS derivation package -- revision 8 (December 2026)
=====================================================

WHAT THIS IS
  Notes and code for computing the phonon-limited T1 of a strain-coupled emitter (SiV centre) at any position in a
  phononic crystal from COMSOL: strain-projected LDOS -> broadband acoustic Purcell factor F -> T1_local = T1_bulk / F.
  Start with the PDF, Sec. I (plain-language overview) and Sec. XVI (final status).

FILES
  LDOS_displacement_strain_derivation_v8.pdf   the notes (IEEE two-column, 16 pages)
  latex/  ldos_v8.tex, IEEEtran.cls, figA..figF   LaTeX source; compile with:  pdflatex ldos_v8.tex  (run twice)

  code/   comsol_postprocess.py   COMSOL export -> zone-averaged LDOS, F, T1 (command line or import)
          test_postprocess.py     10 tests with known answers   (python test_postprocess.py, ~35 s)
          make_examples.py        writes examples/ (synthetic COMSOL-format tables) and runs the script on them
          examples/               example_eigen_*.csv, example_forced_*.csv, out_*  (FORMAT DEMO ONLY, not your device)
          fe3d.py                 small 3-D finite-element solver used by the tests (stand-in for COMSOL)
          verify_*.py             numerical checks behind every number in the notes, with results_*.txt

  Verification scripts and outputs:
    verify_all.py       -> results.txt                toy-chain identities, bulk formulas, figA, figC
    verify_supp.py      -> results_supp.txt           checks of supplied excerpts, tetrahedron DOS
    verify_primary.py   -> results_primary.txt        Klotz / Kepesidis / Meesala / Jahnke numbers, figB
    verify_quantum.py   -> results_quantum.txt        exact dynamics vs golden rule
    verify_exact.py     -> results_exact.txt          single damped mode; cubic bulk; finite crystal in the gap, figE
    verify_cubic.py     -> results_cubic.txt          cubic-anisotropic bulk LDOS (diamond, silicon)
    verify_gap.py       -> results_gap.txt            in-gap LDOS vs loss-factor floor
    verify_fe_bulk.py   -> results_fe_bulk.txt        3-D FE bulk vs continuum laws, dipole offset, damping tails (slow)
    verify_fe_pnc.py    -> results_fe_pnc.txt         3-D FE phononic crystal, F at four sites, figD (~2.5 min)
    verify_fe_fsens.py  -> results_fe_fsens.txt       sensitivity of F to f/d
    verify_review.py    -> results_review.txt         NEW: cross-checks vs Haroon, Schmidt, Klotz; wedge test (figF); SiV pairing
    test_postprocess.py -> results_postprocess_tests.txt   NEW: tests of the post-processing code
  Requirements: Python 3, numpy, scipy (some verify scripts), matplotlib.

NEW IN REVISION 8
  1. Cross-checks against Haroon & Machnikowski 2026 (bulk spectral density to 1e-6; same formalism), Schmidt et al. 2018
     (radiated power of an elastic point source to 1e-12), Clouet et al. 2018 (elastic dipole = force-dipole source),
     Rosen et al. 2019, Klotz et al. (PRL vs arXiv Eq. 7), Nikolaev et al. 2009.
  2. ERROR FIXED (present since v4): a projected LDOS needs the WHOLE Brillouin zone or one half of it (k and -k are
     equivalent), not the irreducible wedge.  Test: wedge-only sampling gives errors from -65% to +84%. (Step 22b, Fig. F)
  3. Frequency-resolution rule for the k-grid (Step 22c); 1-D form checked against Haroon Eq. 11 (Step 22d).
  4. SiV strain-term pairing proved from the sigma_d mirror of the defect; Meesala Eq. 6 and Joe et al. Eq. 6 have the
     labels swapped (Step 14).
  5. Where the golden rule fails near band edges (Step 23b); terminology of F vs the single-mode Purcell factor (Step 25);
     slab models: the plain cell is a membrane, not bulk -- use --bulk-cubic for F relative to bulk (Step 27).
  6. Literature map and an honest novelty assessment (Sec. XIII).
  7. Post-processing code with tests (Sec. XIV).
  8. Revision history table listing the errors of v4 and where each is fixed (Table I).

QUICK START WITH YOUR COMSOL MODEL (details: Sec. XIV of the PDF)
  Eigenmode route (Study 1, Floquet, sweep kx, ky over a uniform grid on the WHOLE zone or ky > 0):
    * Eigenvalue Solver -> Output -> Scaling of eigenvectors = Mass matrix
    * Point Evaluation at the emitter point of solid.eXX, solid.eYY, solid.eZZ, solid.eXY, solid.eYZ, solid.eXZ,
      all solutions -> Table -> Export (.csv)
    * python comsol_postprocess.py eigen --crystal modes.csv --a 534e-9 --dims 2 --fq 46e9 --fwin 3e9 \
          --lineshape gauss --width 0.3e9 --orient 111 --model-axes "1,0,0;0,1,0;0,0,1" \
          --bulk-cubic 1079e9,124e9,578e9,3515 --T1bulk 27e-9 --out site1
  Frequency-domain route (Study 2 with the force dipoles of Table IV):
    * python comsol_postprocess.py forced --crystal Y.csv --ycols Y_Sx,Y_Sy --a 534e-9 --dims 2 --fq 46e9 \
          --bulk-cubic 1079e9,124e9,578e9,3515 --T1bulk 27e-9
  The script refuses k-grids that do not cover the zone (or half), and prints resolution and convergence checks.
  NOTE: the SiV is a diamond defect; use diamond constants for an SiV. For another emitter in silicon, the operator
  (weights d, f and frame) must be replaced by that emitter's strain coupling.

STATUS (see Sec. XVI)
  Settled: derivation chain, COMSOL read-outs, force dipole, zone average, golden rule, T1_local = T1_bulk/F,
           bulk laws, cross-checks with published formulas, post-processing code (10/10 tests).
  Open:    absolute bulk rate (first principles 3-4x faster than measured; does not affect F);
           no run yet on your COMSOL model or comparison with measured T1 (needs Kuruma SI + your exports).

Supersedes all earlier versions (v3-v7).
