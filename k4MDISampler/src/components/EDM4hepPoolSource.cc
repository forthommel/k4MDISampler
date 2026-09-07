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
#include <podio/Reader.h>

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <string>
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
      std::ifstream nf(m_directory.value() + "/ngen.txt");  // written by make_pool.py
      if (nf)
        nf >> ngen;
    }
    m_nGeneratedResolved = ngen;
    if (files.empty()) {
      error() << "No input files" << endmsg;
      return StatusCode::FAILURE;
    }
    m_reader = podio::makeReader(files);
    m_size = m_reader.getEntries(std::string(m_category));
    if (m_size == 0) {
      error() << "No events in category " << m_category.value() << endmsg;
      return StatusCode::FAILURE;
    }
    info() << "Pool of " << m_size << " events from " << files.size() << " file(s), N_gen = " << ngen << endmsg;
    return StatusCode::SUCCESS;
  }

  std::size_t size() const override { return m_size; }

  podio::Frame getFrame(std::size_t index) const override {
    // ROOT access is not thread-safe
    std::lock_guard lock(m_mutex);
    return m_reader.readEvent(index);
  }

  std::optional<double> numberGenerated() const override {
    if (m_nGeneratedResolved > 0)
      return m_nGeneratedResolved;
    return std::nullopt;
  }

private:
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
  double m_nGeneratedResolved{-1.};
  mutable podio::Reader m_reader{};
  mutable std::mutex m_mutex;
  std::size_t m_size{0};
};
DECLARE_COMPONENT(EDM4hepPoolSource)
