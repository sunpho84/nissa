#ifndef _OMELYAN_INTEGRATOR_HPP
#define _OMELYAN_INTEGRATOR_HPP

#include "multipseudo_rhmc_step.hpp"
#include "force_diagnostics.hpp"

namespace nissa
{
  /// Compute the quark force used by molecular dynamics and record optional diagnostics
  void compute_md_quark_force(EoField<quad_su3>& F,
                              EoField<quad_su3>& conf,
                              std::vector<std::vector<pseudofermion_t>>& pf,
                              theory_pars_t& theory_pars,
                              hmc_evol_pars_t& simul_pars,
                              std::vector<rat_approx_t>& rat_appr,
                              ForceDiagnostics* diagnostics);

  /// Apply a quark-force kick evaluated at a temporary force-displaced gauge configuration
  void evolve_momenta_with_displaced_quark_force(EoField<quad_su3>& H,
                                                 EoField<quad_su3>& conf,
                                                 std::vector<std::vector<pseudofermion_t>>& pf,
                                                 theory_pars_t& theory_pars,
                                                 hmc_evol_pars_t& simul_pars,
                                                 std::vector<rat_approx_t>& rat_appr,
                                                 const double displacement,
                                                 const double dt,
                                                 ForceDiagnostics* diagnostics);

  /// Evolve an RHMC trajectory with the nested Omelyan integrator
  void Omelyan_integrator(EoField<quad_su3>& H,
			  EoField<quad_su3>& conf,
			  std::vector<std::vector<pseudofermion_t>>& pf,
			  theory_pars_t& theory_pars,
			  hmc_evol_pars_t& simul_pars,
			  std::vector<rat_approx_t>& rat_appr,
			  ForceDiagnostics* diagnostics=nullptr);
  /// Evolve kinetic plus gauge action over one outer half-step using fourth-order substeps
  /// Only the first call applies an initial kick; every nonfinal call includes the next initial kick
  void hessian_free_gauge_evolver(EoField<quad_su3>& H,
                                  EoField<quad_su3>& conf,
                                  const theory_pars_t& theory,
                                  const hmc_evol_pars_t& settings,
                                  const bool first,
                                  const bool last,
                                  ForceStatistics* statistics);

  /// Nested fourth-order displaced-force integration at the fermion and gauge timescales
  void hessian_free_integrator(EoField<quad_su3>& H,
                               EoField<quad_su3>& conf,
                               std::vector<std::vector<pseudofermion_t>>& pf,
                               theory_pars_t& theory,
                               hmc_evol_pars_t& settings,
                               std::vector<rat_approx_t>& poles,
                               ForceDiagnostics* diagnostics=nullptr);

}

#endif
