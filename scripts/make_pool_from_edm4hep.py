#!/usr/bin/env python3
"""ddsim over generator-level EDM4hep files made by FCCPhysics' beam_backgrounds convert_edm4hep.py.

Those files hold photons as MCParticles (status 1, vertex at the sampler plane, time relative to
the IP), one `metadata` frame (nPrimariesTotal, chargeFraction, bunchIntensity) and `nPrimaries`
per event. ddsim keeps the metadata frame, renamed 'meta', so EDM4hepPoolSource can read N_gen and
particles-per-bunch from the pool itself. Run in a key4hep environment (needs podio, ddsim).
One ddsim job per file (ddsim has been seen to crash when given several EDM4hep inputs).
Existing outputs are skipped, so an interrupted run can be resumed.

  make_pool_from_edm4hep.py --indir gen/halo --outdir pool/halo \
      --compact $K4GEO/FCCee/CLD/compact/CLD_o2_v07/CLD_o2_v07.xml --ddsim-steering cld_steer.py
"""
import argparse, glob, os, subprocess
from podio import root_io


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--indir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--compact", required=True)
    ap.add_argument("--ddsim-steering", default=None)
    ap.add_argument("--ddsim", default="ddsim")
    ap.add_argument("--max-files", type=int, default=None)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    files = sorted(glob.glob(os.path.join(a.indir, "*.root")))[: a.max_files]
    for f in files:
        out = os.path.join(a.outdir, os.path.basename(f).replace(".root", "_sim.root"))
        if os.path.exists(out):
            continue
        n = len(root_io.Reader(f).get("events"))
        if n == 0:
            continue
        cmd = [a.ddsim, "--compactFile", a.compact, "--inputFiles", f, "--outputFile", out,
               "--numberOfEvents", str(n)]
        if a.ddsim_steering:
            cmd += ["--steeringFile", a.ddsim_steering]
        print("+", " ".join(cmd), flush=True)
        subprocess.run(cmd, check=True)


if __name__ == "__main__":
    main()
