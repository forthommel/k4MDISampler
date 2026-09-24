#!/usr/bin/env python3
"""BDSIM sampler-plane ROOT file -> DD4hep ".hepevt" (long format) + JSON of N_gen / N_kept.

One BDSIM event (one primary) -> one HepEvt event, so that ddsim output has the same
event <-> primary mapping and the pool efficiency eps = N_kept / N_gen is exact.
Events with no hit on the sampler are counted in N_gen but not written.

Units in:  BDSIM  x,y,z [m], xp,yp,zp unit-momentum fractions, p,energy [GeV], T [ns]
Units out: HepEvt px,py,pz,E,m [GeV], vertex [mm], time [mm/c]   (DDG4 Geant4EventReaderHepEvtLong)

Sampler -> detector frame: R (3x3) and shift (m) are given on the command line:
  --rot-y-mrad   rotation about y (e.g. half the crossing angle, sign per beam)
  --shift X Y Z  translation of the sampler origin in the detector frame [m]
  --flip-z       reverse z (beam travelling towards -z in the detector frame)
Optional straight-line drift to a plane z = --drift-to-z (detector frame, m): NO field.
ASSUMPTIONS TO CHECK for your setup: sampler-local axes, sign of the crossing angle, T
being the time since the primary start (add --t0-ns if the IP is not at t = 0).

Usage: bdsim2hepevt.py in.root --sampler Sampler_name -o out.hepevt [--ids pdg ...]
Requires: uproot, numpy, awkward.
"""
import argparse, json, math
import numpy as np
import uproot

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
    # Fiducial cuts: drop particles that cannot matter, BEFORE the expensive Geant4 step.
    # They are applied in the detector frame, after the optional drift. Straight-line, no field.
    # Be conservative: particles hitting the beam pipe or masks make showers that reach the detector.
    ap.add_argument("--inward", action="store_true",
                    help="keep only particles moving towards z = 0 (needs a start plane with z != 0)")
    ap.add_argument("--min-pt-gev", type=float, default=0.0)
    ap.add_argument("--max-r-start-m", type=float, default=None,
                    help="drop particles starting beyond this radius at the start plane")
    ap.add_argument("--max-r-at-z0-m", type=float, default=None,
                    help="drop particles whose straight line is beyond this radius at z = 0 "
                         "(set from the detector aperture plus a margin for field bending)")
    a = ap.parse_args()

    f = uproot.open(a.input)
    tree = f["Event"]
    br = a.sampler + "."
    # tree[...] avoids uproot treating the dot in 'Sampler.n' as an expression
    arrs = {k: tree[f"{br}{k}"].array(entry_stop=a.max_events, library="ak")
            for k in ["n", "x", "y", "z", "xp", "yp", "zp", "p", "T", "partID", "energy"]}
    n_gen = len(arrs["n"])
    # BDSIM header (events requested) as a cross-check on the tree length
    n_req = None
    try:
        n_req = int(f["Header"]["Header.nEventsRequested"].array(library="np")[0])
    except Exception:
        pass

    th = a.rot_y_mrad * 1e-3
    R = np.array([[math.cos(th), 0, math.sin(th)], [0, 1, 0], [-math.sin(th), 0, math.cos(th)]])
    if a.flip_z:
        R = R @ np.diag([1, 1, -1])  # applied in sampler frame first
    shift = np.array(a.shift)

    n_kept = 0
    n_part = 0
    n_hit_events = 0          # events with at least one sampler hit, before the fiducial cuts
    n_part_in = 0
    cutcount = {"inward": 0, "min_pt": 0, "r_start": 0, "r_at_z0": 0}
    with open(a.output, "w") as out:
        for ev in range(n_gen):
            n = int(arrs["n"][ev])
            if n == 0:
                continue
            n_hit_events += 1
            n_part_in += n
            lines = []
            for i in range(n):
                p = float(arrs["p"][ev][i])
                if p < a.min_p_gev:
                    continue
                pdg = int(arrs["partID"][ev][i])
                d = np.array([arrs["xp"][ev][i], arrs["yp"][ev][i], arrs["zp"][ev][i]], float)
                pos = np.array([arrs["x"][ev][i], arrs["y"][ev][i], float(arrs["z"][ev]) * 0.0], float)  # on the plane
                t = float(arrs["T"][ev][i]) + a.t0_ns
                e = float(arrs["energy"][ev][i])
                beta = p / e if e > 0 else 1.0
                d, pos = R @ d, R @ pos + shift
                if a.drift_to_z is not None:
                    if d[2] == 0:
                        continue
                    s = (a.drift_to_z - pos[2]) / d[2]  # metres along the direction
                    pos = pos + s * d
                    t += s * 1e3 / (beta * C_MM_NS)
                # --- fiducial cuts (counted separately so the effect can be validated) ---
                if a.inward and pos[2] != 0 and d[2] * pos[2] > 0:
                    cutcount["inward"] += 1; continue
                if p * math.hypot(d[0], d[1]) < a.min_pt_gev:
                    cutcount["min_pt"] += 1; continue
                if a.max_r_start_m is not None and math.hypot(pos[0], pos[1]) > a.max_r_start_m:
                    cutcount["r_start"] += 1; continue
                if a.max_r_at_z0_m is not None and d[2] != 0:
                    s0 = -pos[2] / d[2]
                    if math.hypot(pos[0] + s0 * d[0], pos[1] + s0 * d[1]) > a.max_r_at_z0_m:
                        cutcount["r_at_z0"] += 1; continue
                mom = p * d
                m2 = max(e * e - p * p, 0.0)
                lines.append((pdg, mom, e, math.sqrt(m2), pos * 1e3, t * C_MM_NS))
            if not lines:
                continue
            n_kept += 1
            n_part += len(lines)
            out.write(f"{len(lines)}\n")
            for pdg, mom, e, m, v, tmm in lines:
                out.write(f"1 {pdg} 0 0 0 0 {mom[0]:.8e} {mom[1]:.8e} {mom[2]:.8e} {e:.8e} {m:.8e} "
                          f"{v[0]:.6f} {v[1]:.6f} {v[2]:.6f} {tmm:.6f}\n")
    meta = {"input": a.input, "sampler": a.sampler, "N_gen": n_gen, "N_requested_header": n_req,
            "N_kept": n_kept, "N_events_with_hit_before_cuts": n_hit_events,
            "N_particles_in": n_part_in, "N_particles_written": n_part, "cuts_removed": cutcount, "eps": n_kept / n_gen if n_gen else None}
    with open(a.output + ".json", "w") as j:
        json.dump(meta, j, indent=2)
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
