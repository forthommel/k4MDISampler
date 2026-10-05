"""One bunch crossing of SR background from the FCCPhysics BDSIM samples (halo + core), CLD_o2_v07.

Pools come from:  BDSIM (beam_backgrounds/bdsim, e.g. config/LCC_v2short)
   -> convert_edm4hep.py (generator-level photons + metadata)
   -> scripts/make_pool_from_edm4hep.py (ddsim, CLD) -> pool/<name>/*_sim.root
Normalisation comes from the pool metadata: mu = bunchIntensity * chargeFraction * N_events / sum(nPrimaries).
halo and core are separate sources (charge fractions 0.01 and 0.99 in their sample_config.py).
That repository describes counts per bunch crossing for ONE beam: add a mirrored source for the other beam.
"""
from Configurables import (EventDataSvc, EventHeaderCreator, UniqueIDGenSvc, MDISampler, EDM4hepPoolSource)
from k4FWCore import ApplicationMgr, IOSvc

halo = EDM4hepPoolSource("Halo", Directory="pool/halo")   # N_gen and N_p from metadata
core = EDM4hepPoolSource("Core", Directory="pool/core")

TRACKERS = ["VertexBarrelCollection", "VertexEndcapCollection",
            "InnerTrackerBarrelCollection", "InnerTrackerEndcapCollection",
            "OuterTrackerBarrelCollection", "OuterTrackerEndcapCollection"]
CALOS = ["ECalBarrelCollection", "ECalEndcapCollection", "HCalBarrelCollection",
         "HCalEndcapCollection", "HCalRingCollection", "LumiCalCollection"]

mdi = MDISampler("MDISampler",
    Sources=[halo, core],
    # ParticlesPerBunch left empty -> taken from each pool's metadata
    # Poisson=True is right when a pool event holds few primaries (use --events-per-file large in
    # convert_edm4hep.py); for big chunks (one 5e5-primary event) use Poisson=False (stochastic rounding)
    Poisson=True,
    TrackerHitCollections=TRACKERS, CaloHitCollections=CALOS,
    OutputMCParticles="MDIMCParticles",
    OutputSimTrackerHits=["MDI" + c for c in TRACKERS],
    OutputSimCalorimeterHits=["MDI" + c for c in CALOS],
    OutputCaloHitContributions=["MDI" + c + "Contributions" for c in CALOS],
)
iosvc = IOSvc("IOSvc"); iosvc.Output = "mdi_SR_bunch.root"
ApplicationMgr(TopAlg=[EventHeaderCreator("EventHeaderCreator"), mdi], EvtSel="NONE", EvtMax=100,
               ExtSvc=[EventDataSvc("EventDataSvc"), UniqueIDGenSvc("UniqueIDGenSvc")])
