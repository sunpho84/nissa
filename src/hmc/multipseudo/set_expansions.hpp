#ifndef _SET_EXPANSIONS_HPP
#define _SET_EXPANSIONS_HPP

#include "new_types/rat_approx.hpp"
#include "hmc/multipseudo/multipseudo_rhmc_step.hpp"

namespace nissa
{
  /// Add or remove the staggered mass-squared term from the rational poles
  void shift_staggered_rational_poles(const theory_pars_t& theory,
				    std::vector<rat_approx_t>& poles,
				    const double sign);

  /// Estimate the largest positive fermion-kernel eigenvalue, including a ten-percent margin
  double max_eigenval(const quark_content_t& quark,
                      EoField<quad_su3>& eo_conf,
                      EoField<clover_term_t>* Cl,
                      const EoField<quad_u1>& backfield,
                      const int& niters);

  /// Fit staggered rational factors, or set exact-pair heatbath/inverse metadata for twisted clover
  void set_expansions(std::vector<rat_approx_t>& rat_appr,
		      EoField<quad_su3>& eo_conf,
		      const theory_pars_t& theory_pars,
		      const hmc_evol_pars_t& evol_pars);
}

#endif
