#!/usr/bin/env python3
"""BDSIM sampler-plane ROOT file -> DD4hep ".hepevt" (long format) + JSON of N_gen / N_kept.

One BDSIM event (one primary) -> one HepEvt event, so that ddsim output has the same
event <-> primary mapping and the pool efficiency eps = N_kept / N_gen is exact.
Events with no hit on the sampler, or none surviving the cuts, are counted in N_gen only.

Units in:  BDSIM  x,y,z [m], xp,yp,zp unit-momentum fractions, p,energy [GeV], T [ns]
Units out: HepEvt px,py,pz,E,m [GeV], vertex [mm], time [mm/c]   (DDG4 Geant4EventReaderHepEvtLong)

Frame: sampler -> detector via --rot-y-mrad, --shift X Y Z [m], --flip-z (ASSUMPTIONS: check signs).
Optional straight-line drift to the plane z = --drift-to-z (no field), then fiducial cuts:
  --inward, --min-pt-gev, --max-r-start-m, --max-r-at-z0-m   (straight-line, no field)
  --field-npz F --roi-r-m R --roi-z-m Z   field-aware: keep a particle only if its curved path
                                          (RK4 in the (r,z) field grid F) enters r<R, |z|<Z.
  --uniform-bz-t B                         same with a uniform field (tests).
Particles of unknown charge are kept (conservative). Cuts are applied in the order above.
Requires: uproot, numpy, awkward.
"""
import argparse, json, math, os, sys
import numpy as np
import awkward as ak
import uproot

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fieldprop

C_MM_NS = 299.792458  # mm/ns


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input")
    ap.add_argument("--sampler", required=True, help="sampler name (branch is '<name>.')")
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--rot-y-mrad", type=float, default=0.0)
    ap.add_argument("--shift", type=float, nargs=3, default=[0, 0, 0], metavar=("X", "Y", "Z"))
    ap.add_argument("--flip-z", action="store_true")
    ap.add_argument("--drift-to-z", type=float, default=None)
    ap.add_argument("--t0-ns", type=float, default=0.0)
    ap.add_argument("--min-p-gev", type=float, default=0.0)
    ap.add_argument("--max-events", type=int, default=None)
    ap.add_argument("--inward", action="store_true", help="keep only particles moving towards z = 0")
    ap.add_argument("--min-pt-gev", type=float, default=0.0)
    ap.add_argument("--max-r-start-m", type=float, default=None)
    ap.add_argument("--max-r-at-z0-m", type=float, default=None)
    ap.add_argument("--field-npz", default=None)
    ap.add_argument("--uniform-bz-t", type=float, default=None)
    ap.add_argument("--roi-r-m", type=float, default=None)
    ap.add_argument("--roi-z-m", type=float, default=None)
    ap.add_argument("--field-ds-m", type=float, default=0.005, help="RK4 step; keep well below the ROI size")
    ap.add_argument("--field-smax-m", type=float, default=10.0, help="max path length followed")
    a = ap.parse_args()
    if a.t0_ns is None:
        ap.error("--t0-ns is required: BDSIM's T is measured from the beam start, not the IP "
                 "(use 0 explicitly if you know T is already IP-relative)")

    f = uproot.open(a.input)
    tree = f["Event"]
    br = a.sampler + "."
    names = ["x", "y", "xp", "yp", "zp", "p", "T", "partID", "energy"]
    # tree[...] avoids uproot treating the dot in 'Sampler.n' as an expression
    cnt = tree[br + "p"].array(entry_stop=a.max_events, library="ak")
    n_gen = len(cnt)
    n_per_ev = ak.to_numpy(ak.num(cnt))
    fl = {k: ak.to_numpy(ak.flatten(tree[br + k].array(entry_stop=a.max_events, library="ak"))).astype(float)
          for k in names}
    ev = np.repeat(np.arange(n_gen), n_per_ev)
    n_req = None
    try:
        n_req = int(f["Header"]["Header.nEventsRequested"].array(library="np")[0])
    except Exception:
        pass
    n_hit_events = int((n_per_ev > 0).sum())
    n_in = len(ev)

    # --- frame transform (vectorised) ---
    th = a.rot_y_mrad * 1e-3
    R = np.array([[math.cos(th), 0, math.sin(th)], [0, 1, 0], [-math.sin(th), 0, math.cos(th)]])
    if a.flip_z:
        R = R @ np.diag([1, 1, -1])
    d = R @ np.stack([fl["xp"], fl["yp"], fl["zp"]]) if n_in else np.zeros((3, 0))
    d = d.T
    pos = (R @ np.stack([fl["x"], fl["y"], np.zeros(n_in)])).T + np.array(a.shift)
    p, e, pdg = fl["p"], fl["energy"], fl["partID"].astype(int)
    t = fl["T"] + a.t0_ns
    beta = np.where(e > 0, p / np.where(e > 0, e, 1), 1.0)
    alive = p >= a.min_p_gev
    cuts = {"min_p": int((~alive).sum()), "drift_parallel": 0, "inward": 0, "min_pt": 0,
            "r_start": 0, "r_at_z0": 0, "field_roi": 0}

    if a.drift_to_z is not None:
        bad = alive & (d[:, 2] == 0)
        cuts["drift_parallel"] = int(bad.sum())
        alive &= ~bad
        s = np.where(d[:, 2] != 0, (a.drift_to_z - pos[:, 2]) / np.where(d[:, 2] != 0, d[:, 2], 1), 0.0)
        pos = pos + s[:, None] * d
        t = t + s * 1e3 / (np.where(beta > 0, beta, 1) * C_MM_NS)

    def apply(name, keep):
        nonlocal alive
        drop = alive & ~keep
        cuts[name] = int(drop.sum())
        alive = alive & keep

    if a.inward:
        apply("inward", ~((pos[:, 2] != 0) & (d[:, 2] * pos[:, 2] > 0)))
    if a.min_pt_gev > 0:
        apply("min_pt", p * np.hypot(d[:, 0], d[:, 1]) >= a.min_pt_gev)
    if a.max_r_start_m is not None:
        apply("r_start", np.hypot(pos[:, 0], pos[:, 1]) <= a.max_r_start_m)
    if a.max_r_at_z0_m is not None:
        dz = np.where(d[:, 2] != 0, d[:, 2], 1)
        s0 = -pos[:, 2] / dz
        r0 = np.hypot(pos[:, 0] + s0 * d[:, 0], pos[:, 1] + s0 * d[:, 1])
        apply("r_at_z0", (r0 <= a.max_r_at_z0_m) | (d[:, 2] == 0))

    if a.field_npz or a.uniform_bz_t is not None:
        if a.roi_r_m is None or a.roi_z_m is None:
            ap.error("field cut needs --roi-r-m and --roi-z-m")
        field = fieldprop.Field(uniform_bz=a.uniform_bz_t, npz=a.field_npz)
        q = fieldprop.charge_of(pdg)
        unknown = np.isnan(q)
        idx = np.where(alive & ~unknown)[0]
        keep = np.ones(n_in, bool)
        if len(idx):
            keep[idx] = fieldprop.reaches_roi(field, pos[idx], d[idx], p[idx], q[idx], a.roi_r_m, a.roi_z_m,
                                              ds=a.field_ds_m, smax=a.field_smax_m)
        apply("field_roi", keep)
        cuts["unknown_charge_kept"] = int((alive & unknown).sum())

    m = np.sqrt(np.maximum(e * e - p * p, 0.0))
    mom = p[:, None] * d
    kept_idx = np.where(alive)[0]
    n_kept = 0
    with open(a.output, "w") as out:
        if len(kept_idx):
            evk = ev[kept_idx]
            bounds = np.flatnonzero(np.diff(evk)) + 1
            for grp in np.split(kept_idx, bounds):
                n_kept += 1
                out.write(f"{len(grp)}\n")
                for i in grp:
                    v = pos[i] * 1e3
                    out.write(f"1 {pdg[i]} 0 0 0 0 {mom[i,0]:.8e} {mom[i,1]:.8e} {mom[i,2]:.8e} "
                              f"{e[i]:.8e} {m[i]:.8e} {v[0]:.6f} {v[1]:.6f} {v[2]:.6f} {t[i] * C_MM_NS:.6f}\n")
    meta = {"input": a.input, "sampler": a.sampler, "N_gen": n_gen, "N_requested_header": n_req,
            "N_kept": n_kept, "N_events_with_hit_before_cuts": n_hit_events,
            "N_particles_in": n_in, "N_particles_written": int(alive.sum()), "cuts_removed": cuts,
            "eps": n_kept / n_gen if n_gen else None}
    with open(a.output + ".json", "w") as j:
        json.dump(meta, j, indent=2)
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
