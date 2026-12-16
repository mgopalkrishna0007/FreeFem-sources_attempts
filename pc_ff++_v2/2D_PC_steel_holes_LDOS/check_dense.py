#!/usr/bin/env python3
"""check_dense.py -- exact identity test of the two routes on a coarse FreeFem++ mesh.

export_dense.edp writes K(k), M, the readout vectors of a point force and of the exact SiV force
dipole, and g = b^H (K - zM)^{-1} b from FreeFem++'s sparse direct solver.  Here the COMPLETE
generalised eigenproblem K v = lambda M v is solved densely and
        g_modes(z) = sum_alpha |r^T v_alpha|^2 / (lambda_alpha - z)           (Eqs. 15, 23)
is compared with the direct solve (the identity of Steps 16-19: frequency-domain dipole = mode sum).
Also: (i) the lowest ARPACK eigenpairs of FreeFem++ (as used by ldos_eigen.edp, with the explicit
mass normalisation) against the dense ones: eigenvalues and the weights |r^T v|^2;
(ii) the Hermiticity of K and positivity of M.
Usage: python3 check_dense.py <dir with dense_*.txt>   -> prints a JSON summary
"""
import sys, json, re
import numpy as np
import scipy.linalg as sla


def read_ff_matrix(path):
    lines = open(path).read().splitlines()
    i = 0
    while lines[i].lstrip().startswith("#"):
        i += 1
    hdr = lines[i].split()
    n, m, nnz, fortran = int(hdr[0]), int(hdr[1]), int(hdr[2]), int(hdr[4])
    A = np.zeros((n, m), complex)
    for ln in lines[i + 1:i + 1 + nnz]:
        t = ln.split()
        r, c = int(t[0]) - fortran, int(t[1]) - fortran
        v = t[2].strip("()").split(",")
        A[r, c] += float(v[0]) + 1j * float(v[1])
    return A


def main(d):
    K = read_ff_matrix(d + "/dense_K.txt")
    M = read_ff_matrix(d + "/dense_M.txt")
    R = np.loadtxt(d + "/dense_r.txt", skiprows=1)
    rf = R[:, 0] + 1j * R[:, 1]
    rs = R[:, 2] + 1j * R[:, 3]
    G = np.loadtxt(d + "/dense_g.txt", comments="#")
    faS = float(re.search(r"faScale ([0-9.eE+-]+)", open(d + "/dense_g.txt").readline()).group(1))
    herm = np.abs(K - K.conj().T).max() / np.abs(K).max()
    Mr = M.real
    msym = np.abs(Mr - Mr.T).max() / np.abs(Mr).max()
    lam, V = sla.eigh(K, Mr)                     # V^H M V = I
    out = {"ndof": int(K.shape[0]), "K_hermiticity": herm, "M_symmetry": msym,
           "M_min_eig": float(np.linalg.eigvalsh(Mr).min()), "lambda_min": float(lam.min())}
    wf = np.abs(rf @ V) ** 2                    # |r^T v|^2
    ws = np.abs(rs @ V) ** 2
    rows = []
    worst = 0.0
    for fa, eps, gfr, gfi, gsr, gsi in G:
        z = (fa / faS + 1j * eps / faS) ** 2
        gf = np.sum(wf / (lam - z)); gs = np.sum(ws / (lam - z))
        ef = abs(gf - (gfr + 1j * gfi)) / abs(gfr + 1j * gfi)
        es = abs(gs - (gsr + 1j * gsi)) / abs(gsr + 1j * gsi)
        eif = abs(gf.imag - gfi) / abs(gfi); eis = abs(gs.imag - gsi) / abs(gsi)
        worst = max(worst, ef, es, eif, eis)
        rows.append(dict(fa=fa, eps=eps, rel_err_force=ef, rel_err_dipole=es, rel_err_Im_force=eif, rel_err_Im_dipole=eis))
    out["direct_vs_modesum"] = rows
    out["direct_vs_modesum_worst"] = worst
    # ARPACK lowest modes
    A = np.loadtxt(d + "/dense_arpack.txt")
    n = len(A)
    out["arpack_eig_rel_err"] = float(np.max(np.abs(A[:, 0] - lam[:n]) / np.abs(lam[:n])))
    # weights: compare sums over (near-)degenerate groups to be phase/basis independent
    groups = []
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(lam[j + 1] - lam[i]) < 1e-7 * abs(lam[i]):
            j += 1
        groups.append((i, j))
        i = j + 1
    ef = max(abs(A[i:j + 1, 2].sum() - wf[i:j + 1].sum()) / max(wf[i:j + 1].sum(), 1e-300) for i, j in groups)
    es = max(abs(A[i:j + 1, 3].sum() - ws[i:j + 1].sum()) / max(ws[i:j + 1].sum(), 1e-300) for i, j in groups)
    out["arpack_weight_rel_err_force"] = float(ef)
    out["arpack_weight_rel_err_dipole"] = float(es)
    # how much of Im g comes from modes outside the lowest 12 (the tail that a truncated mode sum misses)
    tails = []
    for fa, eps, gfr, gfi, gsr, gsi in G:
        z = (fa / faS + 1j * eps / faS) ** 2
        t_f = np.sum(wf[12:] / (lam[12:] - z)).imag / gfi
        t_s = np.sum(ws[12:] / (lam[12:] - z)).imag / gsi
        tails.append(dict(fa=fa, eps=eps, tail_fraction_force=t_f, tail_fraction_dipole=t_s))
    out["tail_fraction_beyond_12_modes"] = tails
    return out


if __name__ == "__main__":
    res = main(sys.argv[1] if len(sys.argv) > 1 else "results")
    print(json.dumps(res, indent=1, default=float))
