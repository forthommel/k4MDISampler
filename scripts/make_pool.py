#!/usr/bin/env python3
"""Build an MDI pool: bdsim -> bdsim2hepevt -> ddsim -> <outdir>/pool_NNN.root + ngen.txt

Each chunk i uses seed = seed0 + i. ngen.txt holds the TOTAL number of BDSIM primaries
tracked (N_gen), used by EDM4hepPoolSource for eps = N_events / N_gen.
Run it by hand, or let EDM4hepPoolSource call it via GenerateCommand when the pool is empty.
Commands are run as subprocesses on purpose: BDSIM and ddsim each own a Geant4 run manager.

Example (CLD_o2_v07, one beam, sampler 'mdi_plane'):
  make_pool.py --gmad beam1.gmad --sampler mdi_plane --outdir pool/beam1 \
     --nchunks 10 --ngenerate 100000 --compact $K4GEO/FCCee/CLD/compact/CLD_o2_v07/CLD_o2_v07.xml \
     --ddsim-steering cld_steer.py --rot-y-mrad -15 --drift-to-z 0.0
"""
import argparse, json, os, shlex, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))


def run(cmd, cwd=None):
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=cwd, check=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gmad", required=True)
    ap.add_argument("--sampler", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--nchunks", type=int, default=1)
    ap.add_argument("--ngenerate", type=int, required=True, help="BDSIM primaries per chunk")
    ap.add_argument("--seed0", type=int, default=1)
    ap.add_argument("--compact", required=True, help="DD4hep compact XML of the detector")
    ap.add_argument("--ddsim-steering", default=None)
    ap.add_argument("--bdsim", default="bdsim")
    ap.add_argument("--ddsim", default="ddsim")
    # forwarded to bdsim2hepevt.py
    ap.add_argument("--rot-y-mrad", default="0")
    ap.add_argument("--shift", nargs=3, default=["0", "0", "0"])
    ap.add_argument("--flip-z", action="store_true")
    ap.add_argument("--drift-to-z", default=None)
    ap.add_argument("--t0-ns", default="0")
    ap.add_argument("--conv-args", default="",
                    help='extra bdsim2hepevt.py options, e.g. "--inward --min-pt-gev 0.001 --max-r-at-z0-m 0.1"')
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    n_gen_total = 0
    for i in range(a.nchunks):
        tag = f"{i:03d}"
        raw = os.path.join(a.outdir, f"bdsim_{tag}")  # bdsim appends .root
        hep = os.path.join(a.outdir, f"chunk_{tag}.hepevt")
        out = os.path.join(a.outdir, f"pool_{tag}.root")
        run([a.bdsim, f"--file={a.gmad}", f"--outfile={raw}", f"--ngenerate={a.ngenerate}",
             f"--seed={a.seed0 + i}", "--batch"])
        conv = [sys.executable, os.path.join(HERE, "bdsim2hepevt.py"), raw + ".root", "--sampler", a.sampler,
                "-o", hep, "--rot-y-mrad", a.rot_y_mrad, "--shift", *a.shift, "--t0-ns", a.t0_ns]
        if a.flip_z: conv.append("--flip-z")
        if a.drift_to_z is not None: conv += ["--drift-to-z", a.drift_to_z]
        conv += shlex.split(a.conv_args)
        run(conv)
        meta = json.load(open(hep + ".json"))
        n_gen_total += meta["N_gen"]
        if meta["N_kept"] == 0:
            print(f"chunk {tag}: no events reached the sampler, skipping ddsim")
            continue
        cmd = [a.ddsim, "--compactFile", a.compact, "--inputFiles", hep, "--outputFile", out,
               "--numberOfEvents", str(meta["N_kept"])]
        if a.ddsim_steering: cmd += ["--steeringFile", a.ddsim_steering]
        run(cmd)
        os.remove(raw + ".root")  # keep disk use down; the hepevt + json stay for provenance
    with open(os.path.join(a.outdir, "ngen.txt"), "w") as f:
        f.write(f"{n_gen_total}\n")
    print("N_gen total:", n_gen_total)


if __name__ == "__main__":
    main()
