#!/usr/bin/env python3
"""Guinea-Pig(++) incoherent-pair file -> one .hepevt file per bunch crossing.

One Guinea-Pig run simulates ONE bunch crossing, so one output file = one pool event = one crossing and
the sampler draws exactly one per crossing (Multiplicity = 1, Mode "fixed").

Input format ASSUMED from the Guinea-Pig wiki (secondaries.dat), whitespace separated:
  E[GeV] (positive electron, negative positron), vx/c, vy/c, vz/c, process label, pair label
  and, only if your version/config writes them (--positions): x, y, z in nm after vz/c.
Check your version's header: FCC-ee updated GUINEA-PIG++ files may differ. Particles are written at the
IP (or at their stored positions), t = 0, status 1.

Optional field-aware fiducial cut (uses an (r,z) field grid or a uniform field):
  --shell-r-m R --shell-z-m Z : keep only pairs whose curved path goes beyond r = R (the beam pipe) while |z| < Z.
Pairs that curl inside the pipe or leave along it never touch material; dropping them is the main saving.
Particles of unknown charge cannot occur here (e+/e- only).
Usage: guineapig2hepevt.py pairs_001.dat pairs_002.dat ... --outdir gen/pairs [--field-npz F | --uniform-bz-t 2]
"""
import argparse, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fieldprop

ME = 0.000510998950   # GeV


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--positions", action="store_true", help="columns 5-7 are x,y,z in nm; process/label follow")
    ap.add_argument("--min-e-gev", type=float, default=0.0)
    ap.add_argument("--field-npz", default=None)
    ap.add_argument("--uniform-bz-t", type=float, default=None)
    ap.add_argument("--shell-r-m", type=float, default=None)
    ap.add_argument("--shell-z-m", type=float, default=None)
    ap.add_argument("--ds-m", type=float, default=0.002)
    ap.add_argument("--smax-m", type=float, default=2.0)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    field = None
    if a.shell_r_m is not None:
        if a.shell_z_m is None or (a.field_npz is None and a.uniform_bz_t is None):
            ap.error("--shell-r-m needs --shell-z-m and a field (--field-npz or --uniform-bz-t)")
        field = fieldprop.Field(uniform_bz=a.uniform_bz_t, npz=a.field_npz)
    n_files = 0
    tot_in = tot_out = 0
    for path in a.inputs:
        d = np.loadtxt(path, ndmin=2)
        E = np.abs(d[:, 0])
        pdg = np.where(d[:, 0] > 0, 11, -11)
        v = d[:, 1:4]
        pos = d[:, 4:7] * 1e-6 if a.positions else np.zeros((len(d), 3))   # nm -> mm
        keep = E > np.maximum(a.min_e_gev, ME * 1.0000001)
        p = np.sqrt(np.maximum(E * E - ME * ME, 0.0))
        mom = v * E[:, None]                      # px = (vx/c) * E
        tot_in += len(d)
        if field is not None:
            idx = np.where(keep)[0]
            dirn = mom[idx] / np.linalg.norm(mom[idx], axis=1, keepdims=True)
            ok = fieldprop.reaches_shell(field, pos[idx] * 1e-3, dirn, p[idx], np.where(pdg[idx] == 11, -1.0, 1.0),   # charge: e- = -1, e+ = +1
                                         
                                         a.shell_r_m, a.shell_z_m, ds=a.ds_m, smax=a.smax_m)
            keep[idx] = ok
        sel = np.where(keep)[0]
        tot_out += len(sel)
        out = os.path.join(a.outdir, os.path.basename(path) + ".hepevt")
        with open(out, "w") as f:
            f.write(f"{len(sel)}\n")
            for i in sel:
                f.write(f"1 {pdg[i]} 0 0 0 0 {mom[i,0]:.8e} {mom[i,1]:.8e} {mom[i,2]:.8e} {E[i]:.8e} {ME:.8e} "
                        f"{pos[i,0]:.6e} {pos[i,1]:.6e} {pos[i,2]:.6e} 0.0\n")
        n_files += 1
    meta = {"bunch_crossings": n_files, "particles_in": tot_in, "particles_written": tot_out}
    with open(os.path.join(a.outdir, "pairs_meta.json"), "w") as j:
        json.dump(meta, j, indent=2)
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
