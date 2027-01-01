#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <optional>

#include "base/chrono_history.hpp"
#include "hmc/fermions/pseudofermions_generation.hpp"
#include "hmc/hmc.hpp"
#include "hmc/momenta/momenta_generation.hpp"
#include "routines/ios.hpp"
#include "routines/math_routines.hpp"

#include "Omelyan_integrator.hpp"
#include "fermion_factors.hpp"
#include "md_reversibility.hpp"
#include "multipseudo_rhmc_step.hpp"
#include "set_expansions.hpp"
#include "theory_action.hpp"

namespace nissa
{
  void shift_staggered_rational_poles(const theory_pars_t& theory,
				    std::vector<rat_approx_t>& poles,
				    const double sign)
  {
    // Approximations are written in A=D^dagger*D+m^2, the staggered solvers act on D^dagger*D
    const auto factors=fermion_factors(theory);
    for(size_t ifactor=0;ifactor<factors.size();ifactor++)
      {
	const quark_content_t& q=theory.quarks[factors[ifactor].flavour];
	if(q.discretiz==ferm_discretiz::ROOT_STAG)
	  for(int i=0;i<nappr_per_quark;i++)
	    poles[ifactor*nappr_per_quark+i].shift_all_poles(sign*sqr(q.mass));
      }
  }
  
  namespace
  {
    /// Prepare a forward trajectory and compute its initial action, or load a backward check
    double start_rhmc_trajectory(MdReversibilityState& state,
				 EoField<quad_su3>& out_conf,
				 const EoField<quad_su3>& in_conf,
				 EoField<quad_su3>& H,
				 std::vector<std::vector<pseudofermion_t>>& pf,
				 std::optional<EoField<quad_su3>>& smeared,
				 theory_pars_t& theory,
				 hmc_evol_pars_t& settings,
				 std::vector<rat_approx_t>& poles,
				 const bool reversibility_check_in_progress,
				 std::vector<double>* factorActions)
    {
      double initial_action=0;
      pf=allocate_pseudofermions(theory,settings.npseudo_fs);
      if(reversibility_check_in_progress)
	{
	  load_reversibility_start(state,out_conf,H,pf,settings.reversibility_check_data_path);
	  shift_staggered_rational_poles(theory,poles,1);
	}
      else
	{
	  out_conf=in_conf;
	  // Pseudofermion generation temporarily applies phases to its gauge field
	  smeared.emplace("trajectory action gauge field",WITH_HALO);
	  theory.fsmear_pars.smear(*smeared,out_conf);
	  
	  auto& fermion_conf=*smeared;
	  set_expansions(poles,fermion_conf,theory,settings);
	  shift_staggered_rational_poles(theory,poles,1);
	  const double pf_action=generate_pseudofermions(pf,fermion_conf,theory,settings,poles,factorActions);
	  generate_hmc_momenta(H);
	  initial_action=full_theory_action(out_conf,fermion_conf,H,pf,theory,settings,poles,pf_action,factorActions);
	}
      
      return initial_action;
    }
  }
  
  double multipseudo_rhmc_step(EoField<quad_su3>& out_conf,
			       const EoField<quad_su3>& in_conf,
			       theory_pars_t& theory,
			       hmc_evol_pars_t& settings,
			       std::vector<rat_approx_t>& poles,
			       const int itraj,
			       const bool reversibility_check_in_progress,
			       const std::string& staged_checkpoint_path,
			       ForceDiagnostics* measured)
  {
    if((reversibility_check_in_progress or not staged_checkpoint_path.empty()) and theory.topotential_pars.flag)
      CRASH("MD reversibility checkpoints require TopoPotential = None");
    
    if(reversibility_check_in_progress)
      VERBOSITY_LV1_MASTER_PRINTF("Backward check of trajectory %d\n",itraj);
    else
      MASTER_PRINTF("Trajectory %d->%d\n",itraj,itraj+1);
    const double start_time=take_time();
    
    // The new pseudofermions change the sources of the force solves, whose past solutions do not
    // forecast them, and a rejection or the backward check moves the configuration back
    flush_chrono_histories();
    MdReversibilityState check;
    EoField<quad_su3> H("H");
    std::vector<std::vector<pseudofermion_t>> pf;
    std::optional<EoField<quad_su3>> smeared;
    
    const int each=settings.diagnostics_force_each;
    const bool measure=not reversibility_check_in_progress and each>0 and (itraj+1)%each==0;
    
    // The actions of the factors give the energy violation of each level
    std::vector<double> initialFactorActions;
    const double initial_action=
      start_rhmc_trajectory(check,out_conf,in_conf,H,pf,smeared,theory,settings,
			    poles,reversibility_check_in_progress,measure?&initialFactorActions:nullptr);
    
    if(reversibility_check_in_progress)
      H*=-1.0;
    
    auto integration_settings=settings;
    if(reversibility_check_in_progress and check.nsteps>0)
      {
        integration_settings.nmd_steps=check.nsteps;
        integration_settings.hessian_free=check.hessian_free;
        if(check.substeps>0)
          integration_settings.ngauge_substeps=check.substeps;
        integration_settings.nested_steps=check.nested_steps;
      }
    
    ForceDiagnostics diagnostics;
    if(integration_settings.hessian_free)
      hessian_free_integrator(H,out_conf,pf,theory,integration_settings,poles,measure?&diagnostics:nullptr);
    else
      Omelyan_integrator(H,out_conf,pf,theory,integration_settings,poles,measure?&diagnostics:nullptr);
    
    double delta_action=0;
    std::vector<double> finalFactorActions;
    if(reversibility_check_in_progress)
      finish_reversibility_check(check,out_conf,itraj,
				 settings.reversibility_check_data_path,
				 settings.reversibility_report_path,
				 settings.preserve_reversibility_check);
    else
      {
	theory.fsmear_pars.smear(*smeared,out_conf);
	const double final_action=
	  full_theory_action(out_conf,*smeared,H,pf,theory,settings,poles,-1,measure?&finalFactorActions:nullptr);
	delta_action=final_action-initial_action;
	
	if(not staged_checkpoint_path.empty())
	  write_reversibility_data(in_conf,out_conf,H,pf,staged_checkpoint_path,settings);
      }
    
    if(measure)
      {
        const auto factors=fermion_factors(theory);
        if(not diagnostics.levelKickEnergy.empty())
          {
            diagnostics.setEnergyViolation(factors,initialFactorActions,finalFactorActions,delta_action);
            MASTER_PRINTF("Energy violation: %s\n",diagnostics.energyViolationStr().c_str());
          }
        
        FILE* report=open_file(settings.diagnostics_force_path,"a");
        const double nlinks=static_cast<double>(glbVol)*NDIM;
        diagnostics.gauge.report(report,itraj+1,settings.nmd_steps,settings.ngauge_substeps,"gauge",nlinks);
        diagnostics.fermion.report(report,itraj+1,settings.nmd_steps,settings.ngauge_substeps,"fermion",nlinks);
        diagnostics.reportPairs(report,itraj+1,settings.nmd_steps,settings.ngauge_substeps);
        diagnostics.reportEnergyViolation(report,itraj+1,settings.nmd_steps,settings.ngauge_substeps);
        for(size_t ifactor=0;ifactor<diagnostics.factors.size();ifactor++)
          diagnostics.factors[ifactor].report(report,itraj+1,settings.nmd_steps,settings.ngauge_substeps,ifactor,factors[ifactor],nlinks);
        close_file(report);
        
        // Handed to the caller, for the level balance of the step tuning
        if(measured)
          *measured=diagnostics;
      }
    
    shift_staggered_rational_poles(theory,poles,-1);
    VERBOSITY_LV1_MASTER_PRINTF("Total time to perform rhmc step: %lg s\n",take_time()-start_time);
    
    return delta_action;
  }
}
