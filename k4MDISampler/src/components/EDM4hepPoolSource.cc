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

#include <Gaudi/Property.h>
#include <GaudiKernel/AlgTool.h>
#include <GaudiKernel/GaudiException.h>
#include <TROOT.h>
#include <podio/Reader.h>
#include <sys/resource.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

#include "k4MDISampler/IMDIEventSource.h"

/// Pool of EDM4hep events (after ddsim) read from podio files, random access.
class EDM4hepPoolSource : public extends<AlgTool, IMDIEventSource> {
public:
  using extends::extends;

  StatusCode initialize() override {
    if (auto sc = extends::initialize(); sc.isFailure())
      return sc;
    // Optional on-demand pool: if Directory has no .root files, run GenerateCommand
    // (e.g. scripts/make_pool.py: bdsim -> bdsim2hepevt -> ddsim), then use what it wrote.
    std::vector<std::string> files = m_files.value();
    double ngen = m_nGenerated.value();
    if (!m_directory.value().empty()) {
      namespace fs = std::filesystem;
      auto scan = [&] {
        std::vector<std::string> v;
        if (fs::exists(m_directory.value()))
          for (auto& e : fs::directory_iterator(m_directory.value()))
            if (e.path().extension() == ".root")
              v.push_back(e.path().string());
        std::sort(v.begin(), v.end());
        return v;
      };
      files = scan();
      if (files.empty() && !m_generateCommand.value().empty()) {
        info() << "Pool empty, running: " << m_generateCommand.value() << endmsg;
        if (std::system(m_generateCommand.value().c_str()) != 0) {
          error() << "GenerateCommand failed" << endmsg;
          return StatusCode::FAILURE;
        }
        files = scan();
      }
      // ngen.txt is written by make_pool.py *after* all chunks, so it doubles as a completion marker.
      std::ifstream nf(m_directory.value() + "/ngen.txt");
      if (!nf && !m_generateCommand.value().empty() && !files.empty()) {
        error() << "Pool in " << m_directory.value() << " has no ngen.txt: a previous GenerateCommand probably "
                << "failed half-way. Remove the directory content and rerun." << endmsg;
        return StatusCode::FAILURE;
      }
      if (nf) {
        double fromFile = -1.;
        nf >> fromFile;
        if (ngen > 0 && fromFile > 0 && std::abs(fromFile - ngen) > 0.5)
          warning() << "NumberGenerated (" << ngen << ") differs from ngen.txt (" << fromFile
                    << "); keeping NumberGenerated" << endmsg;
        else if (ngen <= 0)
          ngen = fromFile;
      }
    }
    if (files.empty()) {
      error() << "No input files" << endmsg;
      return StatusCode::FAILURE;
    }
    // Normalisation from the converter's metadata frame (jeyserma/FCCPhysics beam_backgrounds:
    // category "meta" after ddsim, "metadata" before): N_gen = sum(nPrimariesTotal) over files,
    // particles per bunch = chargeFraction * bunchIntensity. Used only where not given explicitly.
    if (m_readMetadata && (ngen <= 0 || m_ppb <= 0))
      readMetadata(files, ngen);
    m_nGeneratedResolved = ngen;
    if (m_ppb > 0)
      m_ppbResolved = m_ppb;
    // Several threads, each with its own reader (own TFile), need ROOT's thread safety switched on
    ROOT::EnableThreadSafety();
    m_files_resolved = files;
    // Each per-thread reader may hold one handle per file: cap their number to stay under RLIMIT_NOFILE.
    rlimit rl{};
    const std::size_t soft = (getrlimit(RLIMIT_NOFILE, &rl) == 0 && rl.rlim_cur != RLIM_INFINITY) ? rl.rlim_cur : 65536;
    const std::size_t budget = soft > 128 ? (soft * 7) / 10 - 64 : 0;
    m_maxThreadReaders = files.empty() ? 0 : budget / files.size();
    if (m_perThread && m_maxThreadReaders < 2)
      warning() << files.size() << " files vs `ulimit -n` = " << soft
                << ": per-thread readers disabled, using one shared locked reader (raise the limit or merge files)"
                << endmsg;
    m_reader = std::make_unique<podio::Reader>(podio::makeReader(files));
    m_size = m_reader->getEntries(std::string(m_category));
    if (m_size == 0) {
      error() << "No events in category " << m_category.value() << endmsg;
      return StatusCode::FAILURE;
    }
    info() << "Pool of " << m_size << " events from " << files.size() << " file(s), N_gen = " << ngen << endmsg;
    return StatusCode::SUCCESS;
  }

  std::size_t size() const override { return m_size; }

  podio::Frame getFrame(std::size_t index) const override {
    // One reader per worker thread, as long as the file-descriptor budget allows (threads x files);
    // threads beyond the budget, or PerThreadReaders=false, share one locked reader.
    podio::Reader* r = nullptr;
    if (m_perThread && m_maxThreadReaders >= 2) {
      std::lock_guard lock(m_mapMutex);  // held only for the lookup; the read itself is lock-free
      auto it = m_readers.find(std::this_thread::get_id());
      if (it == m_readers.end() && m_readers.size() < m_maxThreadReaders)
        it = m_readers
                 .emplace(std::this_thread::get_id(),
                          std::make_unique<podio::Reader>(podio::makeReader(m_files_resolved)))
                 .first;
      if (it != m_readers.end())
        r = it->second.get();
    }
    if (r)
      return r->readEvent(index);
    std::lock_guard lock(m_mutex);
    return m_reader->readEvent(index);
  }

  std::optional<double> particlesPerBunch() const override {
    if (m_ppbResolved > 0)
      return m_ppbResolved;
    return std::nullopt;
  }

  std::optional<double> numberGenerated() const override {
    if (m_nGeneratedResolved > 0)
      return m_nGeneratedResolved;
    return std::nullopt;
  }

private:
  template <typename T>
  static std::optional<double> param(const podio::Frame& f, const std::string& key) {
    auto v = f.getParameter<T>(key);
    if constexpr (requires { v.has_value(); }) {
      if (!v.has_value())
        return std::nullopt;
      return static_cast<double>(*v);
    } else {
      return static_cast<double>(v);
    }
  }

  void readMetadata(const std::vector<std::string>& files, double& ngen) {
    double total = 0, ppb = -1;
    bool any = false;
    for (const auto& file : files) {
      auto rd = podio::makeReader(file);
      for (const char* cat : {"meta", "metadata"}) {
        const auto cats = rd.getAvailableCategories();
        if (std::ranges::find(cats, std::string(cat)) == cats.end() || rd.getEntries(cat) == 0)
          continue;
        const auto fr = rd.readFrame(cat, 0);
        auto n = param<int>(fr, "nPrimariesTotal");
        if (!n)
          continue;  // ddsim's own "metadata" frame: not ours
        total += *n;
        any = true;
        auto cf = param<double>(fr, "chargeFraction");
        if (!cf)
          cf = param<float>(fr, "chargeFraction");
        auto bi = param<double>(fr, "bunchIntensity");
        if (!bi)
          bi = param<float>(fr, "bunchIntensity");
        if (cf && bi) {
          const double v = *cf * *bi;
          if (ppb > 0 && std::abs(v - ppb) > 1e-6 * ppb)
            warning() << "Files of one pool disagree on chargeFraction*bunchIntensity: " << file << endmsg;
          if (ppb < 0)
            ppb = v;
        }
        break;
      }
    }
    if (!any) {
      info() << "No normalisation metadata found in the pool" << endmsg;
      return;
    }
    if (ngen <= 0)
      ngen = total;
    if (m_ppb <= 0 && ppb > 0)
      m_ppbResolved = ppb;
    info() << "From metadata: N_gen = " << ngen << ", particles per bunch = " << m_ppbResolved << endmsg;
  }

  Gaudi::Property<bool> m_readMetadata{
      this, "ReadMetadata", true, "Read N_gen / particles per bunch from the converter's metadata frame"};
  Gaudi::Property<double> m_ppb{
      this, "ParticlesPerBunch", -1., "Beam particles per bunch for this pool (overrides metadata)"};
  double m_ppbResolved{-1.};
  Gaudi::Property<std::vector<std::string>> m_files{this, "Files", {}, "Input podio files"};
  Gaudi::Property<std::string> m_category{this, "Category", "events", "podio category to read"};
  Gaudi::Property<double> m_nGenerated{this,
                                       "NumberGenerated",
                                       -1.,
                                       "Primary particles simulated to make this pool (N_gen). "
                                       "Needed to compute the efficiency N_events / N_gen"};
  Gaudi::Property<std::string> m_directory{this, "Directory", "", "Pool directory (*.root, plus ngen.txt with N_gen)"};
  Gaudi::Property<std::string> m_generateCommand{
      this, "GenerateCommand", "", "Shell command that fills Directory if it is empty"};
  Gaudi::Property<bool> m_perThread{
      this, "PerThreadReaders", true, "One podio reader per worker thread (true) or one shared, locked reader"};
  double m_nGeneratedResolved{-1.};
  std::vector<std::string> m_files_resolved;
  mutable std::mutex m_mapMutex;
  mutable std::unordered_map<std::thread::id, std::unique_ptr<podio::Reader>> m_readers;
  mutable std::unique_ptr<podio::Reader> m_reader;  // shared, locked; Reader has no default ctor
  mutable std::mutex m_mutex;
  std::size_t m_size{0};
  std::size_t m_maxThreadReaders{0};
};
DECLARE_COMPONENT(EDM4hepPoolSource)
