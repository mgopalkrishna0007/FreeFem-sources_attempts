"""make_examples.py -- writes example COMSOL-format exports (synthetic, from the fe3d.py model crystal; FORMAT
DEMONSTRATION ONLY, not your device) into ./examples and runs comsol_postprocess.py on them.
The column names imitate what COMSOL writes when you export a Point Evaluation / Global Evaluation table."""
import os, sys, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import comsol_postprocess as cp
from test_postprocess import fe_data, write_comsol

EX = os.path.join(HERE, "examples"); os.makedirs(EX, exist_ok=True)
a_SI = 534e-9                               # pretend lattice constant (m)
recs, L = fe_data(Nk=10, kz_plane=0.0)      # 2-D Bloch grid (kx, ky), 10 x 10 midpoints, full zone
plain, _ = fe_data(Nk=10, kz_plane=0.0, homogeneous=True)
fmax = recs[:, 3].real.max()
scale = 46e9 / (0.35 * fmax)                # put the analysis frequency at 46 GHz
def to_SI(r):
    r = r.copy()
    r[:, :2] = r[:, :2].real * L / a_SI     # rad per model length -> rad/m for a 534 nm cell
    r[:, 3] = r[:, 3].real * scale
    return np.delete(r, 2, axis=1)          # drop kz: a slab export has kx, ky only
names = ["kx (rad/m)", "ky (rad/m)", "Eigenfrequency (Hz)", "solid.eXX (1)", "solid.eYY (1)", "solid.eZZ (1)",
         "solid.eXY (1)", "solid.eYZ (1)", "solid.eXZ (1)"]
fq, fw, sig = 46e9, 8e9, 1.0e9
for lab, data in (("crystal", recs), ("plaincell", plain)):
    d = to_SI(data)
    keep = np.abs(d[:, 2].real - fq) < fw + 6 * sig        # only modes that matter for the window
    write_comsol(os.path.join(EX, f"example_eigen_{lab}.csv"), names, list(d[keep].T))

# forced-route example: what Study 2 would give with a loss factor eta (COMSOL sign), channels Sx and Sy
eta = 0.03
Dx, Dy = cp.D_channels(1.3, -0.25)
Dx, _ = cp.D_in_model(Dx, "111", np.eye(3)); Dy, _ = cp.D_in_model(Dy, "111", np.eye(3))
freqs = np.linspace(fq - fw, fq + fw, 33)
for lab, data in (("crystal", recs), ("plaincell", plain)):
    d = to_SI(data)
    E = np.array([[d[:, 3], d[:, 6], d[:, 8]], [d[:, 6], d[:, 4], d[:, 7]], [d[:, 8], d[:, 7], d[:, 5]]])
    sx = np.einsum("ij,ijr->r", Dx, E); sy = np.einsum("ij,ijr->r", Dy, E)
    wn = 2 * np.pi * d[:, 2].real
    ku, inv = np.unique(np.round(d[:, :2].real, 3), axis=0, return_inverse=True)
    rows = []
    for ik, kv in enumerate(ku):
        sel = inv.ravel() == ik
        for f in freqs:
            om = 2 * np.pi * f
            Y = [f * np.imag(np.sum(np.abs(s[sel])**2 / (wn[sel]**2 * (1 - 1j * eta) - om**2))) for s in (sx, sy)]
            rows.append([kv[0], kv[1], f, Y[0], Y[1]])
    rows = np.array(rows).T
    write_comsol(os.path.join(EX, f"example_forced_{lab}.csv"),
                 ["kx (rad/m)", "ky (rad/m)", "freq (Hz)", "Y_Sx (s/kg)", "Y_Sy (s/kg)"], list(rows))

common = ["--a", str(a_SI), "--dims", "2", "--fq", str(fq), "--fwin", str(fw)]
print("\n--- eigen route ---")
cp.main(["eigen", "--crystal", os.path.join(EX, "example_eigen_crystal.csv"),
         "--bulk", os.path.join(EX, "example_eigen_plaincell.csv"), *common, "--lineshape", "gauss",
         "--width", str(sig), "--T1bulk", "27e-9", "--out", os.path.join(EX, "out_eigen")])
print("\n--- forced route ---")
cp.main(["forced", "--crystal", os.path.join(EX, "example_forced_crystal.csv"),
         "--bulk", os.path.join(EX, "example_forced_plaincell.csv"), "--ycols", "Y_Sx,Y_Sy", *common,
         "--T1bulk", "27e-9", "--out", os.path.join(EX, "out_forced")])
