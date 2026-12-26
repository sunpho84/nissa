#ifndef _QUARK_FORCE_HPP
#define _QUARK_FORCE_HPP

#include <map>
#include <vector>

#include "force_diagnostics.hpp"
#include "multipseudo_rhmc_step.hpp"
#include "new_types/rat_approx.hpp"

namespace nissa
{
  void compute_quark_force_finish_computation(EoField<quad_su3>& F,
					      const EoField<quad_su3>& conf);
  
  /// Accumulate unprojected derivatives on fermion links, including fixed-phase pullbacks
  ///
  /// Only the determinant factors on the given integrator level contribute, all of them when it is negative.
  /// With statistics, the cost of each factor is accumulated in it, indexed as fermion_factors, and with
  /// contributions the unprojected force of each factor is stored there, without changing F
  void compute_quark_force_no_stout_remapping(EoField<quad_su3>& F,
                                             EoField<quad_su3>& conf,
                                             const std::vector<std::vector<pseudofermion_t>>& pf,
                                             const theory_pars_t& tp,
                                             const std::vector<rat_approx_t>& appr,
                                             const double residue,
                                             const bool useSinglePrec,
                                             const int level=-1,
                                             std::vector<FactorForceStatistics>* statistics=nullptr,
                                             std::map<size_t,EoField<quad_su3>>* contributions=nullptr);
  
  /// Compute and remap the quark force of the factors on the given level, all of them when negative
  ///
  /// The force solves of every discretization run in FP32, verified in FP64, with useSinglePrec.
  /// With statistics, the cost of each factor is accumulated in it and, with sampleNorms, the norm
  /// of its projected force too; F is computed as without statistics
  void compute_quark_force(EoField<quad_su3>& F,
			   EoField<quad_su3>& conf,
			   std::vector<std::vector<pseudofermion_t>>& pf,
			   const theory_pars_t& physics,
			   const std::vector<rat_approx_t>& appr,
			   const double residue,
			   const bool useSinglePrec=false,
			   const int level=-1,
			   std::vector<FactorForceStatistics>* statistics=nullptr,
			   const bool sampleNorms=true);

}

#endif
