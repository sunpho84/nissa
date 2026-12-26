#ifndef _PSEUDOFERMIONS_GENERATION_HPP
#define _PSEUDOFERMIONS_GENERATION_HPP

#include "hmc/multipseudo/multipseudo_rhmc_step.hpp"

namespace nissa
{
  /// Allocate the pseudofermion fields of each determinant factor, the counts being given per flavour
  std::vector<std::vector<pseudofermion_t>> allocate_pseudofermions(const theory_pars_t& theory,
								  const std::vector<int>& counts);

  /// Apply the twisted-clover heatbath on odd sites using temporarily phased links
  ///
  /// conf is the final smeared configuration. A rational approximation without poles marks the
  /// exact degenerate pair, generated as K_+*eta; otherwise rat is applied to K_+*K_- with the residue
  void generate_root_tm_clov_pseudo_fermion(OddField<spincolor>& pf,
					    EoField<quad_su3>& conf,
					    const EoField<quad_u1>& u1b,
					    const rat_approx_t& rat,
					    const double& residue,
					    const quark_content_t& q,
					    const OddField<spincolor>& eta);
  
  /// Generate the pseudofermions of all factors, returning their action
  ///
  /// The action of each factor is stored in factorActions, when given
  double generate_pseudofermions(std::vector<std::vector<pseudofermion_t>>& pf,
				 EoField<quad_su3>& conf,
				 const theory_pars_t& theory_pars,
				 const hmc_evol_pars_t& simul_pars,
				 const std::vector<rat_approx_t>& rat_appr,
				 std::vector<double>* factorActions=nullptr);
}

#endif
