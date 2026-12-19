#ifndef _QUARK_FORCE_HPP
#define _QUARK_FORCE_HPP

#include "multipseudo_rhmc_step.hpp"
#include "new_types/rat_approx.hpp"

namespace nissa
{
  void compute_quark_force_finish_computation(EoField<quad_su3>& F,
					      const EoField<quad_su3>& conf);
  
  /// Accumulate unprojected derivatives on fermion links, including fixed-phase pullbacks
  void compute_quark_force_no_stout_remapping(EoField<quad_su3>& F,
                                             EoField<quad_su3>& conf,
                                             const std::vector<std::vector<pseudofermion_t>>& pf,
                                             const theory_pars_t& tp,
                                             const std::vector<rat_approx_t>& appr,
                                             const double residue,
                                             const bool useSinglePrec);

  /// Compute and remap the quark force; solver precision selection applies to staggered fields
  void compute_quark_force(EoField<quad_su3>& F,
			   EoField<quad_su3>& conf,
			   std::vector<std::vector<pseudofermion_t>>& pf,
			   const theory_pars_t& physics,
			   const std::vector<rat_approx_t>& appr,
			   const double residue,
			   const bool useSinglePrec=false);

}

#endif
