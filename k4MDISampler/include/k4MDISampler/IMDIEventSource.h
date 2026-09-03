#pragma once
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
};
