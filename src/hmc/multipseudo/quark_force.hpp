#ifndef _QUARK_FORCE_HPP
#define _QUARK_FORCE_HPP

#include <map>
#include <vector>

#include "force_diagnostics.hpp"
#include "multipseudo_rhmc_step.hpp"
#include "new_types/rat_approx.hpp"

namespace nissa
{
  struct FsmearStack;
  
  void compute_quark_force_finish_computation(EoField<quad_su3>& F,
					      const EoField<quad_su3>& conf);
  
  /// Accumulate unprojected derivatives on fermion links, including fixed-phase pullbacks
  ///
  /// Only the determinant factors on the given integrator level contribute, all of them when it is negative.
  /// With statistics, the cost of each factor is accumulated in it, indexed as fermion_factors, and with
  /// contributions the unprojected force of each factor is stored there, without changing F. The
  /// multigrid solves of each exact twisted-clover factor forecast their guesses from as many past
  /// solutions as given in chronoMaxDims, none if it is empty
  void compute_quark_force_no_stout_remapping(EoField<quad_su3>& F,
                                             EoField<quad_su3>& conf,
                                             const std::vector<std::vector<pseudofermion_t>>& pf,
                                             const theory_pars_t& tp,
                                             const std::vector<rat_approx_t>& appr,
                                             const std::vector<double>& residues,
                                             const std::vector<int>& chronoMaxDims,
                                             const bool useMixedPrec,
                                             const int level=-1,
                                             std::vector<FactorForceStatistics>* statistics=nullptr,
                                             std::map<size_t,EoField<quad_su3>>* contributions=nullptr);
  
  /// Pull back a force on the smeared links to the original ones, then project it on the algebra
  ///
  /// Both steps are linear, so forces at the same gauge configuration can be summed before them
  void project_smeared_quark_force(EoField<quad_su3>& F,
                                   const EoField<quad_su3>& conf,
                                   FsmearStack* stack);
  
  /// Compute and remap the quark force of the factors on the given level, all of them when negative
  ///
  /// The force solves of every discretization run in FP32, verified in FP64, with useMixedPrec.
  /// With statistics, the cost of each factor is accumulated in it and, with sampleNorms, the norm
  /// of its projected force too; F is computed as without statistics. A sharedStack, smearing conf,
  /// avoids building it again; without project, F is left on the smeared links, to be projected by
  /// project_smeared_quark_force, which excludes statistics. The multigrid solves forecast their
  /// guesses from as many past solutions as given in chronoMaxDims for each factor, none if empty
  void compute_quark_force(EoField<quad_su3>& F,
			   EoField<quad_su3>& conf,
			   std::vector<std::vector<pseudofermion_t>>& pf,
			   const theory_pars_t& physics,
			   const std::vector<rat_approx_t>& appr,
			   const std::vector<double>& residues,
			   const std::vector<int>& chronoMaxDims,
			   const bool useMixedPrec=false,
			   const int level=-1,
			   std::vector<FactorForceStatistics>* statistics=nullptr,
			   const bool sampleNorms=true,
			   FsmearStack* sharedStack=nullptr,
			   const bool project=true);

}

#endif
