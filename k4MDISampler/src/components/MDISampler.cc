/*
 *  k4MDISampler: a Key4hep-based sampler for machine-detector interface samples
 *  Copyright (C) 2026  Laurent Forthomme
 *
 *  This program is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

// MDISampler: for every output event, draw N_i ~ Poisson(mu_i) (or fixed) MDI events
// from each source i and merge them into ONE event. No signal event is needed:
// an EventHeader (EventHeaderCreator) provides event/run numbers for the seed.
//
//   mu_i = ParticlesPerBunch[i] * eps_i,   eps_i = pool_size_i / N_gen_i
//
// Merge logic follows k4FWCore's OverlayTiming (MCParticles with relations and
// isOverlay, SimTrackerHits, SimCalorimeterHits merged by cellID) for a single BX.

#include <Gaudi/Property.h>
#include <GaudiKernel/ToolHandle.h>
#include <edm4hep/CaloHitContributionCollection.h>
#include <edm4hep/EventHeaderCollection.h>
#include <edm4hep/MCParticleCollection.h>
#include <edm4hep/MutableSimCalorimeterHit.h>
#include <edm4hep/SimCalorimeterHitCollection.h>
#include <edm4hep/SimTrackerHitCollection.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "k4FWCore/Transformer.h"
#include "k4Interface/IUniqueIDGenSvc.h"
#include "k4MDISampler/IMDIEventSource.h"

using retType = std::tuple<edm4hep::MCParticleCollection,
                           std::vector<edm4hep::SimTrackerHitCollection>,
                           std::vector<edm4hep::SimCalorimeterHitCollection>,
                           std::vector<edm4hep::CaloHitContributionCollection>>;

namespace {
  // floor(mu) plus 1 with probability frac(mu): the mean is exactly mu, with no Poisson spread.
  // Right when one pool event stands for many primaries (a chunk), where Poisson would add spurious variance.
  int stochasticRound(double mu, std::mt19937_64& rng) {
    const double fl = std::floor(mu);
    return int(fl) + (std::uniform_real_distribution<double>(0., 1.)(rng) < mu - fl ? 1 : 0);
  }
  int mapIndex(int old, int offset, int n) { return (old >= 0 && old < n) ? offset + old : -1; }
}  // namespace

struct MDISampler : k4FWCore::MultiTransformer<retType(const edm4hep::EventHeaderCollection&)> {
  MDISampler(const std::string& name, ISvcLocator* svc)
      : MultiTransformer(name,
                         svc,
                         {KeyValue("EventHeader", {"EventHeader"})},
                         {KeyValue("OutputMCParticles", "MDIMCParticles"),
                          KeyValues("OutputSimTrackerHits", {}),
                          KeyValues("OutputSimCalorimeterHits", {}),
                          KeyValues("OutputCaloHitContributions", {})}) {}

  StatusCode initialize() override {
    m_uid = service<IUniqueIDGenSvc>("UniqueIDGenSvc", true);
    if (!m_uid)
      return StatusCode::FAILURE;
    const auto n = m_sources.size();
    if (n == 0) {
      error() << "No Sources configured" << endmsg;
      return StatusCode::FAILURE;
    }
    if (m_trackerNames.size() != outputLocations("OutputSimTrackerHits").size() ||
        m_caloNames.size() != outputLocations("OutputSimCalorimeterHits").size() ||
        m_caloNames.size() != outputLocations("OutputCaloHitContributions").size()) {
      error() << "TrackerHitCollections/CaloHitCollections must match the Output* lists in size" << endmsg;
      return StatusCode::FAILURE;
    }
    if (!m_modes.empty() && m_modes.size() != n) {
      error() << "Modes needs one entry per source" << endmsg;
      return StatusCode::FAILURE;
    }
    for (const auto& md : m_modes.value())
      if (md != "poisson" && md != "fixed") {
        error() << "Mode must be poisson or fixed, got " << md << endmsg;
        return StatusCode::FAILURE;
      }
    if (!m_override.empty() && m_override.size() != n) {
      error() << "Multiplicity needs one entry per source" << endmsg;
      return StatusCode::FAILURE;
    }
    if (!m_particlesPerBunch.empty() && m_particlesPerBunch.size() != n) {
      error() << "ParticlesPerBunch needs one entry per source (or none, to take it from the pools' metadata)"
              << endmsg;
      return StatusCode::FAILURE;
    }
    for (std::size_t i = 0; i < n; ++i) {
      if (auto s = m_sources[i].retrieve(); s.isFailure())
        return s;
      // An explicit Multiplicity[i] >= 0 is the mean number of pool events per crossing (e.g. sigma * L per
      // crossing for a luminosity-driven process). A negative entry means: mu = N_p * N_events / N_gen.
      if (!m_override.empty() && m_override[i] >= 0) {
        m_mu.push_back(m_override[i]);
        info() << "Source " << i << ": mu = " << m_mu.back() << " (Multiplicity)" << endmsg;
        continue;
      }
      double np = m_particlesPerBunch.empty() ? -1. : m_particlesPerBunch[i];
      if (np <= 0) {
        const auto fromSrc = m_sources[i]->particlesPerBunch();
        if (!fromSrc) {
          error() << "Source " << i << ": no ParticlesPerBunch given and none in its metadata" << endmsg;
          return StatusCode::FAILURE;
        }
        np = *fromSrc;
      }
      const auto ngen = m_sources[i]->numberGenerated();
      if (!ngen) {
        error() << "Source " << i << " does not provide NumberGenerated" << endmsg;
        return StatusCode::FAILURE;
      }
      const double eps = double(m_sources[i]->size()) / *ngen;
      m_mu.push_back(np * eps);
      info() << "Source " << i << ": N_p = " << np << ", eps = " << eps << ", mu = " << m_mu.back() << endmsg;
    }
    return checkCollections();
  }

  // Fail loudly at start-up if a configured collection is absent from a pool, since a missing
  // collection would otherwise be skipped silently and look like an empty background.
  StatusCode checkCollections() {
    for (std::size_t s = 0; s < m_sources.size(); ++s) {
      const std::size_t n = m_sources[s]->size();
      for (std::size_t idx : {std::size_t(0), n - 1}) {  // first and last event of the pool
        const auto avail = m_sources[s]->getFrame(idx).getAvailableCollections();
        auto missing = [&](const std::string& c) { return std::ranges::find(avail, c) == avail.end(); };
        std::vector<std::string> bad;
        if (m_mergeMC && missing(m_mcName))
          bad.push_back(m_mcName);
        for (const auto& c : m_trackerNames.value())
          if (missing(c))
            bad.push_back(c);
        for (const auto& c : m_caloNames.value())
          if (missing(c))
            bad.push_back(c);
        if (bad.empty())
          continue;
        std::string list;
        for (const auto& c : bad)
          list += " " + c;
        std::string have;
        for (const auto& c : avail)
          have += " " + c;
        const auto msg = "Source " + std::to_string(s) + " (event " + std::to_string(idx) +
                         ") lacks collection(s):" + list + ". Available:" + have;
        if (m_requireCollections) {
          error() << msg << endmsg;
          return StatusCode::FAILURE;
        }
        warning() << msg << endmsg;
      }
    }
    return StatusCode::SUCCESS;
  }

  retType operator()(const edm4hep::EventHeaderCollection& headers) const override {
    // UniqueIDGenSvc hashes (event, run, name): jobs sharing run number and event numbers would
    // otherwise draw identical events. Seed lets parallel jobs be decorrelated explicitly.
    const auto uid = m_uid->getUniqueID(headers[0].getEventNumber(), headers[0].getRunNumber(), name());
    std::mt19937_64 rng(uid ^ (m_seed.value() * 0x9E3779B97F4A7C15ULL));

    edm4hep::MCParticleCollection parts;
    std::vector<edm4hep::SimTrackerHitCollection> trk(m_trackerNames.size());
    std::vector<edm4hep::SimCalorimeterHitCollection> calo;
    std::vector<edm4hep::CaloHitContributionCollection> contribs(m_caloNames.size());
    std::vector<std::map<std::uint64_t, edm4hep::MutableSimCalorimeterHit>> cells(m_caloNames.size());

    // Crossings of the bunch train that contribute to this readout window: the reference crossing (offset 0,
    // where the "event" happens) and CrossingsBefore/CrossingsAfter neighbours, spaced BunchSpacing ns, clipped
    // to the train. Every crossing draws its own N_i ~ Poisson(mu_i) per source, then everything is shifted
    // in time by the crossing's offset and cut with TimeWindows.
    const int L = std::max(1, m_trainLength.value());
    const int pos =
        m_randomPos ? std::uniform_int_distribution<int>(0, L - 1)(rng) : std::clamp(m_physPos.value(), 0, L - 1);
    std::vector<float> offsets;
    for (int kx = -m_before; kx <= m_after; ++kx)
      if (pos + kx >= 0 && pos + kx < L)
        offsets.push_back(float(kx * m_spacing));
    for (const float tOff : offsets)
      for (std::size_t s = 0; s < m_sources.size(); ++s) {
        const bool poisson = m_modes.empty() ? m_poisson.value() : (m_modes[s] == "poisson");
        const int n = poisson ? std::poisson_distribution<int>(m_mu[s])(rng) : stochasticRound(m_mu[s], rng);
        std::uniform_int_distribution<std::size_t> pick(0, m_sources[s]->size() - 1);
        for (int k = 0; k < n; ++k) {
          const auto frame = m_sources[s]->getFrame(pick(rng));
          const auto avail = frame.getAvailableCollections();
          auto has = [&](const std::string& c) { return std::ranges::find(avail, c) != avail.end(); };

          int offset = 0, nBg = 0;
          if (has(m_mcName)) {
            const auto& bg = frame.get<edm4hep::MCParticleCollection>(m_mcName);
            offset = int(parts.size());
            nBg = int(bg.size());
            for (const auto& p : bg) {
              auto c = p.clone(false);
              c.setOverlay(true);
              c.setTime(p.getTime() + tOff);
              parts.push_back(c);
            }
            for (int i = 0; i < nBg; ++i) {
              for (const auto& par : bg[i].getParents())
                if (auto j = mapIndex(par.getObjectID().index, offset, nBg); j >= 0)
                  parts.at(offset + i).addToParents(parts.at(j));
              for (const auto& d : bg[i].getDaughters())
                if (auto j = mapIndex(d.getObjectID().index, offset, nBg); j >= 0)
                  parts.at(offset + i).addToDaughters(parts.at(j));
            }
          }

          for (std::size_t i = 0; i < m_trackerNames.size(); ++i) {
            const auto& cn = m_trackerNames[i];
            if (!has(cn))
              continue;
            const auto [t0, t1] = window(cn);
            for (const auto& h : frame.get<edm4hep::SimTrackerHitCollection>(cn)) {
              const float th = h.getTime() + tOff;
              if (th <= t0 || th >= t1)
                continue;
              auto nh = h.clone(false);
              nh.setOverlay(true);
              nh.setTime(th);
              if (auto j = mapIndex(h.getParticle().getObjectID().index, offset, nBg); j >= 0)
                nh.setParticle(parts.at(j));
              trk[i].push_back(nh);
            }
          }

          for (std::size_t i = 0; i < m_caloNames.size(); ++i) {
            const auto& cn = m_caloNames[i];
            if (!has(cn))
              continue;
            const auto [t0, t1] = window(cn);
            for (const auto& h : frame.get<edm4hep::SimCalorimeterHitCollection>(cn)) {
              auto it = cells[i].find(h.getCellID());
              for (const auto& c : h.getContributions()) {
                const float tc = c.getTime() + tOff;
                if (tc <= t0 || tc >= t1)
                  continue;
                if (it == cells[i].end()) {
                  auto nh = h.clone(false);
                  nh.setEnergy(0);
                  it = cells[i].emplace(h.getCellID(), std::move(nh)).first;
                }
                auto nc = c.clone(false);
                nc.setTime(tc);
                if (auto j = mapIndex(c.getParticle().getObjectID().index, offset, nBg); j >= 0)
                  nc.setParticle(parts.at(j));
                // EDM4hep's addToContributions does not touch the hit energy: sum it explicitly
                contribs[i].push_back(nc);  // in its collection before any hit references it
                it->second.addToContributions(nc);
                it->second.setEnergy(it->second.getEnergy() + nc.getEnergy());
              }
            }
          }
        }
      }
    for (auto& cellMap : cells) {
      edm4hep::SimCalorimeterHitCollection c;
      for (auto& [id, h] : cellMap)
        c.push_back(std::move(h));
      calo.emplace_back(std::move(c));
    }
    return {std::move(parts), std::move(trk), std::move(calo), std::move(contribs)};
  }

private:
  /// Time window [t0, t1] (ns) for a collection: per-collection override "t0,t1" if given, else TimeWindow
  std::pair<float, float> window(const std::string& c) const {
    if (auto it = m_windows.value().find(c); it != m_windows.value().end()) {
      float a = 0, b = 0;
      char sep = 0;
      std::istringstream is(it->second);
      if ((is >> a >> sep >> b) && sep == ',')
        return {a, b};
      warning() << "Ignoring malformed TimeWindows entry for " << c << ": '" << it->second << "' (expected \"t0,t1\")"
                << endmsg;
    }
    if (m_window.value().size() == 2)
      return {static_cast<float>(m_window.value()[0]), static_cast<float>(m_window.value()[1])};
    return {-1e30f, 1e30f};
  }

  Gaudi::Property<std::vector<double>> m_particlesPerBunch{this, "ParticlesPerBunch", {}, "N_p per source"};
  Gaudi::Property<std::vector<double>> m_override{
      this,
      "Multiplicity",
      {},
      "Optional mean pool events per crossing per source; negative = use N_p * N_events / N_gen"};
  Gaudi::Property<std::vector<std::string>> m_modes{
      this,
      "Modes",
      {},
      "Optional per-source draw mode: \"poisson\" or \"fixed\" (stochastic rounding of mu). Empty: use Poisson flag "
      "for all. "
      "A source whose pool event is one whole bunch crossing (Guinea-Pig pairs) is \"fixed\" with Multiplicity 1."};
  Gaudi::Property<std::uint64_t> m_seed{
      this,
      "Seed",
      0,
      "Extra seed mixed with (event, run, name); give each parallel job a different value or run number"};
  Gaudi::Property<int> m_trainLength{this, "NBunchtrain", 1, "Bunches in the train (1 = single crossing)"};
  Gaudi::Property<double> m_spacing{this, "BunchSpacing", 25.0, "Time between crossings in a train [ns]"};
  Gaudi::Property<int> m_before{this, "CrossingsBefore", 0, "Crossings before the reference one to overlay"};
  Gaudi::Property<int> m_after{this, "CrossingsAfter", 0, "Crossings after the reference one to overlay"};
  Gaudi::Property<bool> m_randomPos{
      this, "RandomPositionInTrain", true, "Draw the reference crossing's position in the train per event"};
  Gaudi::Property<int> m_physPos{this, "PositionInTrain", 0, "Fixed position (0-based) if not random"};
  Gaudi::Property<bool> m_poisson{
      this, "Poisson", true, "N ~ Poisson(mu) if true, else stochastic rounding of mu (use for chunked pools)"};
  Gaudi::Property<std::string> m_mcName{this, "MCParticleCollectionName", "MCParticles"};
  Gaudi::Property<bool> m_mergeMC{
      this, "CheckMCParticles", true, "Also require the MCParticle collection in the pools"};
  Gaudi::Property<bool> m_requireCollections{this,
                                             "RequireCollections",
                                             true,
                                             "Fail at start-up if a configured collection is missing from a pool "
                                             "(false: only warn)"};
  Gaudi::Property<std::vector<std::string>> m_trackerNames{this, "TrackerHitCollections", {}};
  Gaudi::Property<std::vector<std::string>> m_caloNames{this, "CaloHitCollections", {}};
  Gaudi::Property<std::vector<double>> m_window{
      this, "TimeWindow", {}, "Optional [t0, t1] ns hit-time window for all collections (empty = no cut)"};
  Gaudi::Property<std::map<std::string, std::string>> m_windows{
      this, "TimeWindows", {}, "Optional per-collection override of TimeWindow, as {\"collection\": \"t0,t1\"} in ns"};
  ToolHandleArray<IMDIEventSource> m_sources{this, "Sources", {}};

  SmartIF<IUniqueIDGenSvc> m_uid;
  std::vector<double> m_mu;
};
DECLARE_COMPONENT(MDISampler)
