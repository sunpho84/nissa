#ifndef _THEORY_ACTION_HPP
#define _THEORY_ACTION_HPP

#include "multipseudo_rhmc_step.hpp"
#include "new_types/rat_approx.hpp"

namespace nissa
{
  /// Compute phi^dagger*(K_+*K_-)^-1*phi for an exact pair on final smeared links
  /// Hopping and clover share the temporary boundary/background phases, restored before returning
  /// The eliminated-block determinant is a separate contribution in full_theory_action
  double compute_root_tm_clov_action(EoField<quad_su3>& conf,
                                    const EoField<quad_u1>& u1b,
                                    const rat_approx_t& rat,
                                    const quark_content_t& q,
                                    const double residue,
                                    const OddField<spincolor>& pf);
  
  double compute_quark_action(EoField<quad_su3>& eo_conf,
			      const std::vector<EoField<quad_u1>>& u1b,
			      const std::vector<std::vector<pseudofermion_t>>& pf,
			      const std::vector<quark_content_t>& quark_content,
			      const hmc_evol_pars_t& simul_pars,
			      const std::vector<rat_approx_t>& rat_appr,
			      std::vector<double>* factorActions=nullptr);
  
  /// Total action of the theory, with the pseudofermion one taken from external_quark_action if not negative
  ///
  /// When factorActions is given, it receives the action of each determinant factor, including the clover
  /// determinant of the factor carrying it; with an external pseudofermion action it must already hold
  /// the pseudofermion part of each factor
  double full_theory_action(const EoField<quad_su3>& eo_conf,
			    EoField<quad_su3>& sme_conf,
			    const EoField<quad_su3>& H,
			    const std::vector<std::vector<pseudofermion_t>>& pf,
			    const theory_pars_t& theory_pars,
			    const hmc_evol_pars_t& simul_pars,
			    const std::vector<rat_approx_t>& rat_appr,
			    const double external_quark_action=-1,
			    std::vector<double>* factorActions=nullptr);
}

#endif
