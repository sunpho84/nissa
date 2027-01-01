#ifndef _CHRONO_HISTORY_HPP
#define _CHRONO_HISTORY_HPP

#include <array>
#include <cstddef>

namespace nissa
{
  /// History of the past solutions of one system, from which the external solver forecasts the
  /// initial guess of the next solve of the same system at a nearby configuration
  ///
  /// The forecast depends on the previous solves, so that the molecular dynamics is reversible
  /// only up to the residue of the solver
  struct ChronoHistory
  {
    /// Index of the history in the external solver, negative for none
    int index{-1};
    
    /// Number of past solutions kept
    int maxDim{0};
    
    /// Whether the history is used
    bool active() const
    {
      return index>=0 and maxDim>0;
    }
  };
  
  /// Histories of the solves of a twisted-clover factor at its twisted mass and at the opposite one
  using ChronoHistoryPair=
    std::array<ChronoHistory,2>;
  
  /// Maximal number of histories of the external solver
  inline constexpr int maxNChronoHistories=12;
  
  /// Histories of the force solves of the given determinant factor and pseudofermion, at the twisted
  /// mass and at the opposite one, keeping maxDim past solutions, none if maxDim is zero
  ///
  /// Each pair of factor and pseudofermion gets its own two histories on first use. They are
  /// used only by the multigrid of QUDA, the native solvers ignoring them
  ChronoHistoryPair chrono_histories_of_factor(const size_t ifactor,
					       const size_t ipf,
					       const int maxDim);
  
  /// Forget the past solutions of all the histories
  ///
  /// Needed at the start of each trajectory: the new pseudofermions change the sources of the force
  /// solves, so that the previous solutions do not forecast them, and after a rejection the
  /// configuration goes back
  void flush_chrono_histories();
}

#endif
