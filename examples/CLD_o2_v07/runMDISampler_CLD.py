"""MDI background-only events for the FCC-ee CLD detector (k4geo CLD_o2_v07).

Step 1 (once per beam / process): build the pool. EDM4hepPoolSource can do it for you
(GenerateCommand), or run scripts/make_pool.py by hand.
Step 2: this file; each output event = Poisson(mu) merged BDSIM primaries per source.

Collection names are the readouts of CLD_o2_v07 in k4geo.
"""
import os
from Gaudi.Configuration import INFO
from Configurables import EventDataSvc, EventHeaderCreator, UniqueIDGenSvc, MDISampler, EDM4hepPoolSource
from k4FWCore import ApplicationMgr, IOSvc

K4GEO = os.environ["K4GEO"]
COMPACT = f"{K4GEO}/FCCee/CLD/compact/CLD_o2_v07/CLD_o2_v07.xml"
MAKE = os.path.join(os.path.dirname(__file__), "../../scripts/make_pool.py")

def pool(name, beam, rot_y_mrad, flip_z=False):
    cmd = (f"python3 {MAKE} --gmad {beam}.gmad --sampler mdi_plane --outdir pool/{name} "
           f"--nchunks 10 --ngenerate 100000 --compact {COMPACT} --ddsim-steering cld_steer.py "
           f"--rot-y-mrad {rot_y_mrad} --drift-to-z 0.0" + (" --flip-z" if flip_z else ""))
    return EDM4hepPoolSource(name, Directory=f"pool/{name}", GenerateCommand=cmd)

# Two beams cross at +-15 mrad to the detector axis (30 mrad total): check the signs for your gmad.
beam1 = pool("Beam1", "beam1", -15)
beam2 = pool("Beam2", "beam2", +15, flip_z=True)

TRACKERS = ["VertexBarrelCollection", "VertexEndcapCollection",
            "InnerTrackerBarrelCollection", "InnerTrackerEndcapCollection",
            "OuterTrackerBarrelCollection", "OuterTrackerEndcapCollection"]
CALOS = ["ECalBarrelCollection", "ECalEndcapCollection",
         "HCalBarrelCollection", "HCalEndcapCollection", "HCalRingCollection", "LumiCalCollection"]

mdi = MDISampler("MDISampler",
    Sources=[beam1, beam2],
    ParticlesPerBunch=[2.0e9, 2.0e9],   # N_p per bunch actually crossing the sampler region; set from the machine parameters
    Poisson=True,
    TrackerHitCollections=TRACKERS,
    CaloHitCollections=CALOS,
    OutputMCParticles="MDIMCParticles",
    OutputSimTrackerHits=["MDI" + c for c in TRACKERS],
    OutputSimCalorimeterHits=["MDI" + c for c in CALOS],
    OutputCaloHitContributions=["MDI" + c + "Contributions" for c in CALOS],
    # optional absolute windows (ns) per collection; one bunch crossing is ~ns-scale for FCC-ee
    TimeWindows={c: [-5.0, 25.0] for c in TRACKERS + CALOS},
)

iosvc = IOSvc("IOSvc")
iosvc.Output = "mdi_CLD_bunch.root"

ApplicationMgr(TopAlg=[EventHeaderCreator("EventHeaderCreator"), mdi],
               EvtSel="NONE", EvtMax=100,
               ExtSvc=[EventDataSvc("EventDataSvc"), UniqueIDGenSvc("UniqueIDGenSvc")],
               OutputLevel=INFO)

# Multithreaded: operator() is const, seeding depends only on (event, run) so results do not
# depend on the thread count, and each thread has its own pool reader. Run with e.g.
#   k4run runMDISampler_CLD.py --num-threads 8 --evt-slots 8     (check `k4run --help`)
# Fiducial cuts go into the pool build, e.g. in pool(): add
#   --conv-args "--inward --min-pt-gev 0.001 --max-r-at-z0-m 0.1"
