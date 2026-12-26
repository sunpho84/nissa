#ifdef HAVE_CONFIG_H
 #include "config.hpp"
#endif

#include "hmc/backfield.hpp"
#include "hmc/gauge/clover_det_action.hpp"
#include "hmc/gauge/gluonic_action.hpp"
#include "hmc/gauge/topological_action.hpp"
#include "hmc/hmc.hpp"
#include "hmc/momenta/momenta_action.hpp"
#include "hmc/multipseudo/fermion_factors.hpp"
#include "hmc/multipseudo/theory_action.hpp"
#include "geometry/geometry_eo.hpp"
#include "inverters/twisted_clover/cgm_invert_tmclovDkern_eoprec_square.hpp"
#include "inverters/staggered/cgm_invert_stD2ee_m2.hpp"
#include "linalgs/linalgs.hpp"
#include "operations/su3_paths/clover_term.hpp"
#include "threads/threads.hpp"

#include <algorithm>

namespace nissa
{
  double compute_root_tm_clov_action(EoField<quad_su3>& conf,
                                    const EoField<quad_u1>& u1b,
                                    const rat_approx_t& rat,
                                    const quark_content_t& q,
                                    const double residue,
                                    const OddField<spincolor>& pf)
  {
    OddField<spincolor> chi("chi");
    
    // Build the Schur operator on the same phased links used by the heatbath
    add_backfield_without_stagphases_to_conf(conf,u1b);
    EoField<clover_term_t> clover("action clover");
    clover_term(clover,q.cSW,conf);
    EvnField<inv_clover_term_t> inverse("action even inverse");
    invert_twisted_clover_term(inverse,q.mass,q.kappa,clover.evenPart);
    
    // A=K_+*K_-: the action is phi^dagger*R(A)*phi
    summ_src_and_all_inv_tmclovDkern_eoprec_square_cgm(chi,conf,q.kappa,clover.oddPart,inverse,q.mass,rat,1000000,residue,pf);
    rem_backfield_without_stagphases_from_conf(conf,u1b);
    
    const double action=
      chi.realPartOfScalarProdWith(pf);
    
    return action;
  }
  
  // Compute the action in the root staggered case
  double compute_root_st_action(EoField<quad_su3>& eo_conf,
				const EoField<quad_u1>& u1b,
				const rat_approx_t& rat,
				const double& residue,
				const EvnField<color>& pf)
  {
    EvnField<color> chi("chi");
    
    add_backfield_with_stagphases_to_conf(eo_conf,u1b);
    summ_src_and_all_inv_stD2ee_m2_cgm(chi,eo_conf,rat,1000000,residue,pf);
    rem_backfield_with_stagphases_from_conf(eo_conf,u1b);
    
    const double action=
      chi.realPartOfScalarProdWith(pf);
    
    return action;
  }
  
  //compute quark action for a set of quark
  double compute_quark_action(EoField<quad_su3>& eo_conf,
			      const std::vector<EoField<quad_u1>>& u1b,
			      const std::vector<std::vector<pseudofermion_t>>& pf,
			      const std::vector<quark_content_t>& quark_content,
			      const hmc_evol_pars_t& simul_pars,
			      const std::vector<rat_approx_t>& rat_appr,
			      std::vector<double>* factorActions)
  {
    double glb_action=0;
    
    const int nfl=quark_content.size();
    const double res=simul_pars.pf_action_residue;
    const auto factors=fermion_factors(quark_content);
    if(factorActions)
      factorActions->assign(factors.size(),0);
    
    //quark action
    
    for(size_t ifactor=0;ifactor<factors.size();ifactor++)
      {
	const int ifl=factors[ifactor].flavour;
	const rat_approx_t& r=rat_appr[nappr_per_quark*ifactor+RAT_APPR_QUARK_ACTION];
	const quark_content_t& q=quark_content[ifl];
	
	for(size_t ipf=0;ipf<pf[ifactor].size();ipf++)
	  {
	    const pseudofermion_t &p=pf[ifactor][ipf];
	    VERBOSITY_LV1_MASTER_PRINTF("Computing action for factor %zu/%zu of flavour %d/%d, pseudofermion %zu/%zu\n",
					ifactor+1,factors.size(),ifl+1,nfl,ipf+1,pf[ifactor].size());
	    
	    //compute chi with background field
	    double flav_action;
	    switch(q.discretiz)
	      {
	      case ferm_discretiz::ROOT_STAG:
		flav_action=compute_root_st_action(eo_conf,u1b[ifl],r,res,std::get<pseudofermion_t::Stag>(p.field));
		break;
	      case ferm_discretiz::ROOT_TM_CLOV:
		flav_action=compute_root_tm_clov_action(eo_conf,
		                                        u1b[ifl],
		                                        r,
		                                        q,
		                                        res,
		                                        std::get<pseudofermion_t::Wilson>(p.field));
		break;
	      default:
		flav_action=0;
		CRASH("still not implemented");
	      }
	    
	    //compute scalar product
	    glb_action+=flav_action;
	    if(factorActions)
	      (*factorActions)[ifactor]+=flav_action;
	  }
	
      }
    
    return glb_action;
  }
  
  //Compute the total action of the rooted staggered e/o improved theory
  double full_theory_action(const EoField<quad_su3>& eo_conf,
			    EoField<quad_su3>& sme_conf,
			    const EoField<quad_su3>& H,
			    const std::vector<std::vector<pseudofermion_t>>& pf,
			    const theory_pars_t& theory_pars,
			    const hmc_evol_pars_t& simul_pars,
			    const std::vector<rat_approx_t>& rat_appr,
			    const double external_quark_action,
			    std::vector<double>* factorActions)
  {
    VERBOSITY_LV1_MASTER_PRINTF("Computing action\n");
    
    /// Quark action
    double quark_action;
    if(external_quark_action>=0)
      {
	VERBOSITY_LV1_MASTER_PRINTF("No need to compute pseudofermion action\n");
	quark_action=external_quark_action;
      }
    else
      quark_action=compute_quark_action(sme_conf,theory_pars.backfield,pf,theory_pars.quarks,simul_pars,rat_appr,factorActions);
    VERBOSITY_LV1_MASTER_PRINTF("Quark_action: %16.16lg\n",quark_action);
    
    /// Gauge action
    const double gluon_action=
      gluonic_action(eo_conf,theory_pars.gauge_action_name,theory_pars.beta);
    VERBOSITY_LV1_MASTER_PRINTF("Gluon_action: %16.16lg\n",gluon_action);
    
    /// Momenta action
    const double mom_action=
      momenta_action(H);
    VERBOSITY_LV1_MASTER_PRINTF("Mom_action: %16.16lg\n",mom_action);
    
    /// Topological action
    const double topo_action=
      (theory_pars.topotential_pars.flag?topotential_action(eo_conf,theory_pars.topotential_pars):0);
    if(theory_pars.topotential_pars.flag)
      VERBOSITY_LV1_MASTER_PRINTF("Topological_action: %16.16lg\n",topo_action);
    
    /// Clover determinant action
    std::vector<double> flavourDetActions;
    const double cl_det_action=
      clover_det_action(theory_pars.quarks,sme_conf,theory_pars.backfield,&flavourDetActions);
    if(factorActions)
      {
        const auto factors=fermion_factors(theory_pars);
        for(size_t ifactor=0;ifactor<factors.size();ifactor++)
          if(factors[ifactor].carriesCloverDeterminant)
            (*factorActions)[ifactor]+=flavourDetActions[factors[ifactor].flavour];
      }
    if(cl_det_action)
      VERBOSITY_LV1_MASTER_PRINTF("Clover determinant action: %16.16lg\n",cl_det_action);
    
    /// Total action
    const double tot_action=
      quark_action+gluon_action+mom_action+topo_action+cl_det_action;
    
    return tot_action;
  }
}
