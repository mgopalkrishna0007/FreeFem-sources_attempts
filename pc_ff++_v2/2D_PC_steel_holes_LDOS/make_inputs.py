#!/usr/bin/env python3
"""make_inputs.py -- writes the site lists and the strain operators read by the FreeFem++ scripts.

Sites (unit cell centred on the hole, a = 1, hole radius R = d/2 = 0.416665):
  * distance series from the HOLE SURFACE (the free surface of the crystal) along three directions:
      theta = 0   towards the thin web between two neighbouring holes (web centre at x = a/2)
      theta = 45  towards the thick node between four holes (cell corner, the point farthest from
                  any surface: 0.29 a from the hole wall)
      theta = 22.5 (no symmetry)
  * symmetry partners (theta = 90 and 135 deg) used to check that the k-sampling respects the C4v
    symmetry of the crystal (whole zone or half zone; the irreducible wedge fails this test).
Operators (S = D_ij eps_ij, D symmetric, model frame x=[100], y=[010], z=[001]=hole axis):
  * SiV channels S_x, S_y of the LDOS notes (Eq. 20), defect axis [111], built with the v8 code
    (LDOS_work/LDOS_v8_code/code/comsol_postprocess.py: D_channels, D_in_model), d = 1.3, f = -0.25
    (only f/d matters for F); the steel crystal is isotropic, so "crystal axes" = model axes.
  * the hydrostatic strain tr(eps) (an emitter coupling to the volume change).
"""
import os, sys, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
V8 = os.path.normpath(os.path.join(HERE, "..", "..", "LDOS_work", "LDOS_v8_code", "code"))
sys.path.insert(0, V8)
sys.dont_write_bytecode = True       # do not leave __pycache__ in LDOS_work/
import comsol_postprocess as cp          # noqa: E402  (the tested v8 post-processing code)

A = 1.0
DA = 0.83333
R = DA * A / 2.0


def site_list():
    s = []
    for dlt in (0.0025, 0.005, 0.01, 0.02, 0.04, 0.06):
        s.append((f"w0_d{dlt:g}", R + dlt, 0.0))
    s.append(("web", A / 2.0, 0.0))                             # web centre (on the cell edge)
    for dlt in (0.0025, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25):
        r = R + dlt
        s.append((f"w45_d{dlt:g}", r / np.sqrt(2), r / np.sqrt(2)))
    s.append(("node", A / 2.0, A / 2.0))                        # cell corner = node centre
    for dlt in (0.01, 0.05):
        r = R + dlt
        th = np.deg2rad(22.5)
        s.append((f"w22_d{dlt:g}", r * np.cos(th), r * np.sin(th)))
    # symmetry partners
    s.append(("w90_d0.01", 0.0, R + 0.01))                     # = C4 image of w0_d0.01
    s.append(("web90", 0.0, A / 2.0))                          # = C4 image of web
    r = R + 0.05
    s.append(("w135_d0.05", -r / np.sqrt(2), r / np.sqrt(2)))  # = mirror image of w45_d0.05
    s.append(("w67_d0.05", (R + 0.05) * np.cos(np.deg2rad(67.5)), (R + 0.05) * np.sin(np.deg2rad(67.5))))  # diag-mirror image of w22_d0.05
    return s


def write_sites(path, sites):
    with open(path, "w") as f:
        f.write(f"{len(sites)}\n")
        for n, x, y in sites:
            f.write(f"{n} {x:.12f} {y:.12f}\n")


def siv_ops(orient="111", d=1.3, f=-0.25):
    Dx, Dy = cp.D_channels(d, f)
    Amod = np.eye(3)
    Dmx, _ = cp.D_in_model(Dx, orient, Amod)
    Dmy, _ = cp.D_in_model(Dy, orient, Amod)
    return Dmx, Dmy


def write_ops(path):
    Dmx, Dmy = siv_ops()
    ops = [("SiVx", Dmx), ("SiVy", Dmy), ("trace", np.eye(3))]
    with open(path, "w") as f:
        f.write(f"{len(ops)}\n")
        for n, D in ops:
            assert np.allclose(D, D.T)
            f.write(n + " " + " ".join(f"{v:.15e}" for v in D.reshape(-1)) + "\n")
    return ops


def finite_sites(ncell=8):
    """sites of the finite-crystal strip (crystal = holes at ((i+1/2)a, 0), i = 0..ncell-1, x in [0, ncell a]):
    node line y = a/2 (centres of the thick nodes, x = i a) and web line y = 0 (thin webs, x = i a),
    from the bulk steel (x < 0) into the crystal centre, plus points 0.01 a from the hole walls of the
    first and of the central hole."""
    s = []
    for x in (-2.0, -1.5, -1.0, -0.5, -0.25):
        s.append((f"bulkN_x{x:g}", x, 0.5 * A))
    for i in range(0, ncell + 1):
        s.append((f"node_x{i}", i * A, 0.5 * A))
    for x in (-1.0, -0.25):
        s.append((f"bulkW_x{x:g}", x, 0.0))
    for i in range(0, ncell // 2 + 1):
        s.append((f"web_x{i}", i * A, 0.0))
    ic = ncell // 2                                   # central hole, centre (ic + 1/2) a
    for hole, tagh in ((0, "first"), (ic, "centre")):
        xc = (hole + 0.5) * A
        for ang in (135.0, 45.0):
            r = R + 0.01
            s.append((f"surf_{tagh}_a{ang:g}", xc + r * np.cos(np.deg2rad(ang)), r * np.sin(np.deg2rad(ang))))
    return s


def write_finite_inputs(ncell=8):
    write_sites(os.path.join(HERE, "sites_finite.txt"), finite_sites(ncell))
    Dmx, Dmy = siv_ops()
    with open(os.path.join(HERE, "ops_finite.txt"), "w") as f:
        f.write("2\n")
        for n, D in (("SiVx", Dmx), ("SiVy", Dmy)):
            f.write(n + " " + " ".join(f"{v:.15e}" for v in D.reshape(-1)) + "\n")
    with open(os.path.join(HERE, "freqs_finite.txt"), "w") as f:
        fr = [1400.0, 1750.0, 2070.0, 2300.0, 2900.0]
        f.write(f"{len(fr)}\n" + "\n".join(f"{v:g}" for v in fr) + "\n")
    hom = [("hom_x0", 0.0, 0.2), ("hom_x2", 2.0, 0.2), ("hom_x4", 4.0, 0.2)]
    write_sites(os.path.join(HERE, "sites_finite_hom.txt"), hom)
    with open(os.path.join(HERE, "freqs_finite_hom.txt"), "w") as f:
        f.write("2\n1400\n2070\n")


def write_forced_inputs():
    s = dict((n, (x, y)) for n, x, y in site_list())
    sel = ["web", "node", "w0_d0.01", "w45_d0.01", "w45_d0.1", "w22_d0.05"]
    write_sites(os.path.join(HERE, "sites_forced.txt"), [(n, *s[n]) for n in sel])
    with open(os.path.join(HERE, "freqs_forced.txt"), "w") as f:
        fr = [800.0, 1400.0, 1800.0, 2070.0, 2300.0, 2900.0]
        f.write(f"{len(fr)}\n" + "\n".join(f"{v:g}" for v in fr) + "\n")


if __name__ == "__main__":
    sites = site_list()
    write_sites(os.path.join(HERE, "sites_cell.txt"), sites)
    ops = write_ops(os.path.join(HERE, "ops_maps.txt"))
    info = {n: [x, y, float(np.hypot(x, y) - R)] for n, x, y in sites}
    with open(os.path.join(HERE, "sites_cell.json"), "w") as f:
        json.dump(info, f, indent=1)
    write_forced_inputs()
    write_finite_inputs(8)
    sd = dict((n, (x, y)) for n, x, y in sites)
    sel3 = ["w45_d0.0025", "w45_d0.01", "w45_d0.05", "w45_d0.1", "w45_d0.2", "node",
            "w0_d0.0025", "w0_d0.01", "w0_d0.04", "web", "w22_d0.05"]
    write_sites(os.path.join(HERE, "sites_3d.txt"), [(n, *sd[n]) for n in sel3])
    print(f"wrote sites_cell.txt ({len(sites)} sites), ops_maps.txt ({len(ops)} operators)")
    for n, D in ops:
        print(n, np.array2string(D, precision=4, suppress_small=True).replace("\n", ""))
