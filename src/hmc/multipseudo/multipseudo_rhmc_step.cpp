#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <optional>

#include "hmc/fermions/pseudofermions_generation.hpp"
#include "hmc/hmc.hpp"
#include "hmc/momenta/momenta_generation.hpp"
#include "operations/su3_paths/plaquette.hpp"
#include "routines/ios.hpp"
#include "routines/math_routines.hpp"

#include "Omelyan_integrator.hpp"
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
    for(int flavour=0;flavour<theory.nflavs();flavour++)
      if(theory.quarks[flavour].discretiz==ferm_discretiz::ROOT_STAG)
	for(int i=0;i<nappr_per_quark;i++)
	  poles[flavour*nappr_per_quark+i].shift_all_poles(sign*sqr(theory.quarks[flavour].mass));
  }
  
  /// Perform a full RHMC step and return the change in Hamiltonian
  double multipseudo_rhmc_step(EoField<quad_su3>& out_conf,
			       const EoField<quad_su3>& in_conf,
			       theory_pars_t& theory_pars,
			       hmc_evol_pars_t& simul_pars,
			       std::vector<rat_approx_t>& rat_appr,
			       const int itraj,
			       const std::string& checkpoint_path)
  {
    MASTER_PRINTF("Trajectory %d->%d\n",itraj,itraj+1);
    MASTER_PRINTF("-----------------------\n");
    
    const double start_time=take_time();
    EoField<quad_su3> H("H");
    out_conf=in_conf;
    auto pf=allocate_pseudofermions(theory_pars,simul_pars.npseudo_fs);
    
    std::optional<EoField<quad_su3>> smeared;
    if(theory_pars.fsmear_pars.nlevels()>0)
      {
	smeared.emplace("smeConf",WITH_HALO);
	VERBOSITY_LV2_MASTER_PRINTF("Smearing the links for pseudofermion generation and initial action computation\n");
	theory_pars.fsmear_pars.smear(*smeared,out_conf);
	
	VERBOSITY_LV2_MASTER_PRINTF("Original plaquette: %16.16lg\n",global_plaquette(out_conf));
	VERBOSITY_LV2_MASTER_PRINTF("Smeared plaquette: %16.16lg\n",global_plaquette(*smeared));
      }
    
    auto& sme_conf=
      smeared?*smeared:out_conf;
    
    set_expansions(rat_appr,sme_conf,theory_pars,simul_pars);
    shift_staggered_rational_poles(theory_pars,rat_appr,1);
    
    const double pf_action=generate_pseudofermions(pf,sme_conf,theory_pars,simul_pars,rat_appr);
    generate_hmc_momenta(H);
    
    const double init_action=
      full_theory_action(out_conf,sme_conf,H,pf,theory_pars,simul_pars,rat_appr,pf_action);
    VERBOSITY_LV2_MASTER_PRINTF("Initial action: %lg\n",init_action);
    
    double delta_action;
    
    // Defer the Metropolis decision until the backward pass has completed
    if(not checkpoint_path.empty())
      {
	smeared.reset();
	evolve_and_write_reversibility_checkpoint(out_conf,H,pf,theory_pars,simul_pars,
						  rat_appr,itraj+1,init_action,checkpoint_path);
	delta_action=0.0;
      }
    else
      {
	Omelyan_integrator(H,out_conf,pf,theory_pars,simul_pars,rat_appr);
	
	if(smeared)
	  {
	    VERBOSITY_LV2_MASTER_PRINTF("Smearing the links for final action computation\n");
	    theory_pars.fsmear_pars.smear(sme_conf,out_conf);
	  }
	
	const double final_action=
	  full_theory_action(out_conf,sme_conf,H,pf,theory_pars,simul_pars,rat_appr);
	VERBOSITY_LV2_MASTER_PRINTF("Final action: %lg\n",final_action);
	delta_action=final_action-init_action;
      }
    
    shift_staggered_rational_poles(theory_pars,rat_appr,-1);
    VERBOSITY_LV1_MASTER_PRINTF("Total time to perform rhmc step: %lg s\n",take_time()-start_time);
    
    return delta_action;
  }
}
