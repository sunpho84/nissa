#ifndef _PSEUDOFERMIONS_GENERATION_HPP
#define _PSEUDOFERMIONS_GENERATION_HPP

#include "hmc/multipseudo/multipseudo_rhmc_step.hpp"

namespace nissa
{
  /// Allocate the requested pseudofermion fields for each flavour
  std::vector<std::vector<pseudofermion_t>> allocate_pseudofermions(const theory_pars_t& theory,
								  const std::vector<int>& counts);

  /// Apply the exact degenerate-pair heatbath K_+*eta on odd sites using temporarily phased links
  /// conf is the final smeared configuration; rat must specify the square-root exponent
  void generate_root_tm_clov_pseudo_fermion(OddField<spincolor>& pf,
					    EoField<quad_su3>& conf,
					    const EoField<quad_u1>& u1b,
					    const rat_approx_t& rat,
					    const quark_content_t& q,
					    const OddField<spincolor>& eta);
  
  double generate_pseudofermions(std::vector<std::vector<pseudofermion_t>>& pf,
				 EoField<quad_su3>& conf,
				 const theory_pars_t& theory_pars,
				 const hmc_evol_pars_t& simul_pars,
				 const std::vector<rat_approx_t>& rat_appr);
}

#endif
