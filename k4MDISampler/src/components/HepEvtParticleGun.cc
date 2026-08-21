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

#include <GaudiKernel/AlgTool.h>
#include <HepMC3/GenEvent.h>
#include <HepMC3/ReaderHEPEVT.h>

#include <filesystem>
#include <random>
#include <regex>

#include "k4MDISampler/IHepMCProviderTool.h"

class HepEvtParticleGun : public AlgTool, virtual public IHepMCProviderTool {
public:
  explicit HepEvtParticleGun(const std::string& type, const std::string& name, const IInterface* parent)
      : AlgTool(type, name, parent),
        path_{this, "path", ".", "HEPEVT directory path"},
        filenames_selection_{
            this, "filenamesSelection", ".*\\.hepevt", "RegEx to select the HEPEVT files in directory"},
        filenames_selection_regex_{filenames_selection_.value()} {}

  inline StatusCode initialize() override {
    info() << __PRETTY_FUNCTION__;
    if (const auto status = AlgTool::initialize(); !status.isSuccess())
      return status;
    if (!std::filesystem::is_directory(path_.value())) {
      error() << "Failed to locate base directory '" << path_ << "'.";
      return StatusCode::FAILURE;
    }

    for (const auto& filename : std::filesystem::directory_iterator(path_.value()))
      if (std::regex_search(filename.path().string(), filenames_selection_regex_))
        hepevt_paths_.emplace_back(filename);

    info() << "Loaded " << hepevt_paths_.size() << " HEPEVT file(s) from '" << path_ << "' directory.";

    event_number_generator_ = std::uniform_int_distribution<unsigned long long>{0, hepevt_paths_.size()};
    return StatusCode::SUCCESS;
  }
  inline StatusCode getNextEvent(HepMC3::GenEvent& hepmc_evt) override {
    const auto& picked_event = hepevt_paths_.at(event_number_generator_(random_engine_));
    info() << "Loaded HEPEVT file '" << picked_event << "'.";
    hepmc_evt.clear();
    if (HepMC3::ReaderHEPEVT(picked_event).read_event(hepmc_evt))
      return StatusCode::SUCCESS;
    warning() << "Failed to read the event at path '" << picked_event << "'.";
    return StatusCode::FAILURE;
  }

private:
  const Gaudi::Property<std::string> path_;
  const Gaudi::Property<std::string> filenames_selection_;
  const std::regex filenames_selection_regex_;

  std::random_device random_device_{};
  std::default_random_engine random_engine_{random_device_()};
  std::uniform_int_distribution<unsigned long long> event_number_generator_;

  std::vector<std::filesystem::path> hepevt_paths_;
};

DECLARE_COMPONENT(HepEvtParticleGun)
