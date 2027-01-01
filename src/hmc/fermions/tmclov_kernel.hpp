#ifndef _TMCLOV_KERNEL_HPP
#define _TMCLOV_KERNEL_HPP

#include <vector>

#include "base/chrono_history.hpp"
#include "base/field.hpp"
#include "hmc/quark_pars.hpp"
#include "new_types/rat_approx.hpp"
#include "new_types/su3.hpp"

namespace nissa
{
  /// Links of a twisted-clover flavour with its background phases, and the clover term built on them
  ///
  /// The phases are added on construction and removed on destruction, so that hopping and
  /// clover terms use the same phased links as the full Dirac operator
  ///
  /// The links are restored from a copy: dividing the phases out again is not exact in floating
  /// point, and would change the checksum by which the external solvers detect a new configuration
  struct TmclovPhasedLinks
  {
    /// Links, phased while the object lives
    EoField<quad_su3>& conf;
    
    /// Background phases
    const EoField<quad_u1>& phases;
    
    /// Links without the phases, restored on destruction
    EoField<quad_su3> unphased;
    
    /// Clover term on the phased links, independent of the twisted mass
    EoField<clover_term_t> clover;
    
    /// Add the phases and build the clover term
    TmclovPhasedLinks(EoField<quad_su3>& conf,
		      const EoField<quad_u1>& phases,
		      const double cSW);
    
    /// Restore the links without the phases
    ~TmclovPhasedLinks();
    
    TmclovPhasedLinks(const TmclovPhasedLinks&)=delete;
    
    TmclovPhasedLinks& operator=(const TmclovPhasedLinks&)=delete;
  };
  
  /// Schur operator K_+ of a twisted-clover flavour at one twisted mass, with A=K_+*K_- and K_-=K_+^dagger
  struct TmclovKernel
  {
    /// Phased links and clover term
    const TmclovPhasedLinks& links;
    
    /// Hopping parameter
    const double kappa;
    
    /// Clover coefficient, needed by the multigrid
    const double cSW;
    
    /// Twisted mass
    const double mass;
    
    /// Inverse of the even twisted clover term at the mass
    EvnField<inv_clover_term_t> inverse;
    
    /// Invert the even clover term of the flavour at the given twisted mass
    TmclovKernel(const TmclovPhasedLinks& links,
		 const quark_content_t& q,
		 const double mass);
    
    /// Apply K_+, or K_- with dag
    void apply(OddField<spincolor>& out,
	       const bool dag,
	       const OddField<spincolor>& in) const;
    
    /// Apply A=K_+*K_-
    void applySquare(OddField<spincolor>& out,
		     const OddField<spincolor>& in) const;
    
    /// Solve A+pole for all poles, the zero one with the multigrid if available, the others with the multishift CG
    ///
    /// With useMixedPrec the multishift solves run in FP32 and are verified in FP64. The multigrid
    /// solves of K_+ and K_- forecast their guesses from the two chrono histories
    void invertShiftedSquares(std::vector<OddField<spincolor>>& out,
			      const std::vector<double>& poles,
			      const double residue,
			      const bool useMixedPrec,
			      const OddField<spincolor>& in,
			      const ChronoHistoryPair& chrono=ChronoHistoryPair{}) const;
    
    /// Solve A, with the multigrid solves of K_+ and K_- forecasting from the two chrono histories
    void invertSquare(OddField<spincolor>& out,
		      const double residue,
		      const bool useMixedPrec,
		      const OddField<spincolor>& in,
		      const ChronoHistoryPair& chrono=ChronoHistoryPair{}) const;
    
    /// Solve K_+, with one multigrid solve if available, forecasting from the chrono history,
    /// otherwise as K_-*A^-1
    ///
    /// With useMixedPrec the CG solve of A runs in FP32 and is verified in FP64
    void invert(OddField<spincolor>& out,
		const double residue,
		const bool useMixedPrec,
		const OddField<spincolor>& in,
		const ChronoHistory& chrono=ChronoHistory{}) const;
    
    /// Apply the rational function R(A), its constant included
    void applyRational(OddField<spincolor>& out,
		       const rat_approx_t& rat,
		       const double residue,
		       const OddField<spincolor>& in) const;
  };
}

#endif
