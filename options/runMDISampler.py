import glob
from Gaudi.Configuration import INFO
from Configurables import EventDataSvc, EventHeaderCreator, UniqueIDGenSvc, MDISampler, EDM4hepPoolSource
from k4FWCore import ApplicationMgr, IOSvc

# Each pool: ddsim output of a BDSIM single-beam-particle sample.
# NumberGenerated = number of primaries BDSIM tracked to produce the pool
# (including the ones with no particle reaching the sampler plane).
beam1 = EDM4hepPoolSource("Beam1Pool", Files=sorted(glob.glob("pool/beam1/*.root")), NumberGenerated=1.0e8)
gas   = EDM4hepPoolSource("BeamGasPool", Files=sorted(glob.glob("pool/gas/*.root")),  NumberGenerated=5.0e7)

iosvc = IOSvc("IOSvc")
iosvc.Output = "mdi_bunch.root"

mdi = MDISampler("MDISampler",
    Sources=[beam1, gas],
    ParticlesPerBunch=[2.0e9, 2.0e9],   # N_p per bunch (or per BX) for each source
    Poisson=True,
    TrackerHitCollections=["VertexBarrelCollection"],
    CaloHitCollections=["ECalBarrelCollection"],
    OutputMCParticles="MDIMCParticles",
    OutputSimTrackerHits=["MDIVertexBarrelCollection"],
    OutputSimCalorimeterHits=["MDIECalBarrelCollection"],
    OutputCaloHitContributions=["MDIECalBarrelContributions"],
)

ApplicationMgr(TopAlg=[EventHeaderCreator("EventHeaderCreator"), mdi],
               EvtSel="NONE", EvtMax=1000,
               ExtSvc=[EventDataSvc("EventDataSvc"), UniqueIDGenSvc("UniqueIDGenSvc")],
               OutputLevel=INFO)
