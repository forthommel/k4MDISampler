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

#ifndef k4MDISampler_IMDIEventSource_h
#define k4MDISampler_IMDIEventSource_h

#include <GaudiKernel/IAlgTool.h>
#include <podio/Frame.h>

#include <cstddef>
#include <optional>

/// A pool of MDI events (one source = one MDI process / beam / loss mechanism).
/// Implementations: EDM4hepPoolSource (this package); later HepEvtSource and
/// BDSIMPoolSource (generates the pool on demand, then behaves like the former).
/// getFrame must be const and thread-safe, and must not depend on hidden state,
/// so that the same index always returns the same event.
class IMDIEventSource : public extend_interfaces<IAlgTool> {
public:
  DeclareInterfaceID(IMDIEventSource, 1, 0);
  /// Number of events in the pool
  virtual std::size_t size() const = 0;
  virtual podio::Frame getFrame(std::size_t index) const = 0;
  /// Number of primary particles simulated to produce the pool (N_gen), if known.
  /// Used for the efficiency eps = size() / N_gen.
  virtual std::optional<double> numberGenerated() const { return std::nullopt; }
  /// Beam particles per bunch this pool represents (e.g. bunchIntensity * chargeFraction), if the
  /// pool carries it in its metadata. Lets MDISampler run without a hand-typed ParticlesPerBunch.
  virtual std::optional<double> particlesPerBunch() const { return std::nullopt; }
};

#endif
