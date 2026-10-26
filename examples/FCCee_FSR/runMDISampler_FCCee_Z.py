"""Realistic one-bunch-crossing MDI background for FCC-ee at the Z pole, CLD_o2_v07.

Beam parameters: FCC Feasibility Study Report (see fccee_parameters.py): 11200 bunches, 2.18e11 e+/bunch.
BDSIM samples: jeyserma/FCCPhysics beam_backgrounds (LCC lattice, Z pole, SR photons, halo + core), whose
sample_config.py assumes 2.02e11 e+/bunch (an earlier parameter set). We therefore override the particles
per bunch so mu follows the current parameters; per-primary yields are NOT rescaled (SR per primary depends
on the lattice and the energy, which are unchanged; the halo fraction would depend on beam lifetime).

One beam only per source; add mirrored sources for the second beam.
Run:  k4run runMDISampler_FCCee_Z.py --num-threads 8 --evt-slots 8
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fccee_parameters import MODES
from Configurables import (EventDataSvc, EventHeaderCreator, UniqueIDGenSvc, MDISampler, EDM4hepPoolSource)
from k4FWCore import ApplicationMgr, IOSvc

Z = MODES["Z"]
WINDOW_NS = (-80.0, 80.0)                      # placeholder readout window
N_BEFORE = N_AFTER = 3                         # crossings overlaid each side: ceil(80 ns / 25 ns)
CHARGE_FRACTION = {"halo": 0.01, "core": 0.99}      # from the FCCPhysics sample_config.py

halo = EDM4hepPoolSource("Halo_e+", Directory="pool/halo")
core = EDM4hepPoolSource("Core_e+", Directory="pool/core")
# Incoherent pairs: Guinea-Pig(++) bunch crossings -> scripts/guineapig2hepevt.py -> make_pool_from_edm4hep.py -> ddsim.
# One pool event = one WHOLE bunch crossing, so exactly one is drawn per crossing (mu = 1, mode "fixed").
pairs = EDM4hepPoolSource("IPC", Directory="pool/pairs", ReadMetadata=False)

TRACKERS = ["VertexBarrelCollection", "VertexEndcapCollection",
            "InnerTrackerBarrelCollection", "InnerTrackerEndcapCollection",
            "OuterTrackerBarrelCollection", "OuterTrackerEndcapCollection"]
CALOS = ["ECalBarrelCollection", "ECalEndcapCollection", "HCalBarrelCollection",
         "HCalEndcapCollection", "HCalRingCollection", "LumiCalCollection"]

mdi = MDISampler("MDISampler",
    Sources=[halo, core, pairs],
    ParticlesPerBunch=[Z["Np"] * CHARGE_FRACTION["halo"], Z["Np"] * CHARGE_FRACTION["core"], -1.],
    Multiplicity=[-1., -1., 1.],           # SR: mu from N_p and the pool; pairs: exactly one Guinea-Pig crossing
    Modes=["poisson", "poisson", "fixed"], # (use "fixed" for SR too if its pool events are 5e5-primary chunks)
    # Use Poisson=True with fine-grained pool events (many events per file); False for 5e5-primary chunks.
    TrackerHitCollections=TRACKERS, CaloHitCollections=CALOS,
    OutputMCParticles="MDIMCParticles",
    OutputSimTrackerHits=["MDI" + c for c in TRACKERS],
    OutputSimCalorimeterHits=["MDI" + c for c in CALOS],
    OutputCaloHitContributions=["MDI" + c + "Contributions" for c in CALOS],
    # Bunch train: Z has 40 trains of 280 bunches, 25 ns apart (gaps of ~0.6 us are far outside any window).
    # The reference crossing sits at a random position in the train, so the first/last bunches of a
    # train see fewer neighbours. Crossings before/after must cover the detector's integration window.
    NBunchtrain=Z["train_length"], BunchSpacing=Z["spacing_ns"],
    CrossingsBefore=N_BEFORE, CrossingsAfter=N_AFTER, RandomPositionInTrain=True,
    # Absolute hit-time windows, applied AFTER the shift by each crossing's time. PLACEHOLDERS: set per
    # subdetector from its real integration / readout window (slow detectors need more crossings).
    TimeWindows={c: list(WINDOW_NS) for c in TRACKERS + CALOS},
)

# Event-level luminosity-driven processes (radiative Bhabha, gamma gamma -> hadrons) are different from the
# Guinea-Pig crossings above: one pool event is ONE collision, so mu = sigma * L_per_crossing, Poisson. Add them as
#   Sources=[..., rbhabha], Multiplicity=[..., sigma_cm2 * per_crossing("Z")["lumi_per_crossing_cm2"]], Modes=[..., "poisson"]
# (gamma gamma -> hadrons is small at the Z: reported < 0.0007 events per crossing at 91.2 GeV.)
# Luminosity-driven backgrounds (incoherent pairs, radiative Bhabha, gamma-gamma -> hadrons) need their OWN
# pools; their mean per crossing is  mu = sigma * L_per_crossing  (see fccee_parameters.per_crossing), not N_p.
# Example, once a pairs pool exists (N_gen = number of simulated collisions of that process):
#   from fccee_parameters import per_crossing
#   sigma_pairs_cm2 = <your value>
#   MDISampler(..., Sources=[halo, core, pairs],
#              Multiplicity=[-1, -1, sigma_pairs_cm2 * per_crossing("Z")["lumi_per_crossing_cm2"]])
# (an entry < 0 means: take mu from N_p * N_events / N_gen; the Poisson flag applies to all sources)

iosvc = IOSvc("IOSvc")
iosvc.Output = "mdi_FCCee_Z_bunch.root"
ApplicationMgr(TopAlg=[EventHeaderCreator("EventHeaderCreator"), mdi], EvtSel="NONE", EvtMax=100,
               ExtSvc=[EventDataSvc("EventDataSvc"), UniqueIDGenSvc("UniqueIDGenSvc")])
