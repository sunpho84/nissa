#ifndef _TMCLOV_EXACT_FACTORS_HPP
#define _TMCLOV_EXACT_FACTORS_HPP

#include "base/chrono_history.hpp"
#include "base/field.hpp"
#include "hmc/multipseudo/fermion_factors.hpp"
#include "hmc/quark_pars.hpp"
#include "new_types/su3.hpp"

namespace nissa
{
  /// Generate the pseudofermion of an exact twisted-clover factor from the gaussian eta
  ///
  /// The action is |K_+(mu)^-1*K_+(mu_1)*phi|^2 for the ratio det[A(mu)/A(mu_1)], |K_+(mu)^-1*phi|^2
  /// for the plain det A(mu): phi=K_+(mu_1)^-1*K_+(mu)*eta, respectively K_+(mu)*eta
  void generate_tmclov_exact_factor_pseudofermion(OddField<spincolor>& pf,
						  EoField<quad_su3>& conf,
						  const EoField<quad_u1>& u1b,
						  const FermionFactor& factor,
						  const quark_content_t& q,
						  const double& residue,
						  const OddField<spincolor>& eta);
  
  /// Action of the pseudofermion of an exact twisted-clover factor
  double compute_tmclov_exact_factor_action(EoField<quad_su3>& conf,
					    const EoField<quad_u1>& u1b,
					    const FermionFactor& factor,
					    const quark_content_t& q,
					    const double& residue,
					    const OddField<spincolor>& pf);
  
  /// Accumulate the derivative of the action of an exact twisted-clover factor, as
  /// summ_the_roottm_clov_eoimpr_quark_force does for the rational factors
  ///
  /// The multigrid solves at the twisted mass of the numerator and at the opposite one forecast
  /// their guesses from the two chrono histories
  void summ_the_tmclov_exact_factor_force(EoField<quad_su3>& F,
					  EoField<quad_su3>& conf,
					  const OddField<spincolor>& pf,
					  const EoField<quad_u1>& u1b,
					  const FermionFactor& factor,
					  const quark_content_t& q,
					  const double residue,
					  const bool addDeterminant,
					  const bool useMixedPrec,
					  const ChronoHistoryPair& chrono=ChronoHistoryPair{});
}

#endif
