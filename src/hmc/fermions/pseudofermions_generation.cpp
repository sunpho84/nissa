#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include "hmc/hmc.hpp"
#include "hmc/fermions/tmclov_exact_factors.hpp"
#include "hmc/fermions/tmclov_kernel.hpp"
#include "hmc/multipseudo/fermion_factors.hpp"
#include "hmc/multipseudo/multipseudo_rhmc_step.hpp"
#include "inverters/staggered/cgm_invert_stD2ee_m2.hpp"
#include "new_types/su3.hpp"
#include "pseudofermions_generation.hpp"

namespace nissa
{
  std::vector<std::vector<pseudofermion_t>> allocate_pseudofermions(const theory_pars_t& theory,
								  const std::vector<int>& counts)
  {
    const auto factors=fermion_factors(theory);
    std::vector<std::vector<pseudofermion_t>> pf(factors.size());
    for(size_t i=0;i<factors.size();i++)
      {
	const int flavour=factors[i].flavour;
        pf[i].reserve(counts[flavour]);
        for(int j=0;j<counts[flavour];j++)
          pf[i].emplace_back(theory.quarks[flavour].discretiz);
      }
    
    return pf;
  }
  
  void generate_root_tm_clov_pseudo_fermion(OddField<spincolor>& pf,
					    EoField<quad_su3>& conf,
					    const EoField<quad_u1>& u1b,
					    const rat_approx_t& rat,
					    const double& residue,
					    const quark_content_t& q,
					    const OddField<spincolor>& eta)
  {
    if(rat.degree()==0)
      CRASH("Twisted-clover heatbath of an exact factor needs generate_tmclov_exact_factor_pseudofermion");
    
    // phi=R(A)*eta, on the same phased links as the full Dirac operator
    const TmclovPhasedLinks links(conf,u1b,q.cSW);
    const TmclovKernel kernel(links,q,q.mass);
    kernel.applyRational(pf,rat,residue,eta);
  }
  
  // Generate the psewudoferimions in the root stag case
  void generate_root_stag_pseudo_fermion(EvnField<color>& pf,
					 EoField<quad_su3>& conf,
					 const EoField<quad_u1>& u1b,
					 const rat_approx_t& rat,
					 const double& residue,
					 const quark_content_t& q,
					 const EvnField<color>& eta)
  {
    add_backfield_with_stagphases_to_conf(conf,u1b);
    summ_src_and_all_inv_stD2ee_m2_cgm(pf,conf,rat,10000000,residue,eta);
    rem_backfield_with_stagphases_from_conf(conf,u1b);
  }
  
  //generate pseudo-fermion
  double generate_pseudo_fermion(pseudofermion_t& pf,
				 EoField<quad_su3>& conf,
				 const EoField<quad_u1>& u1b,
				 const rat_approx_t& rat,
				 const double& residue,
				 const quark_content_t& q)
  {
    //generate the random field
    pseudofermion_t pf_hb_vec(q.discretiz);
    pf_hb_vec.fill();
    
    //invert to perform hv
    switch(q.discretiz)
      {
      case ferm_discretiz::ROOT_STAG:
        generate_root_stag_pseudo_fermion(std::get<pseudofermion_t::Stag>(pf.field),
                                         conf,
                                         u1b,
                                         rat,
                                         residue,
                                         q,
                                         std::get<pseudofermion_t::Stag>(pf_hb_vec.field));
	break;
      case ferm_discretiz::ROOT_TM_CLOV:
        generate_root_tm_clov_pseudo_fermion(std::get<pseudofermion_t::Wilson>(pf.field),
                                            conf,
                                            u1b,
                                            rat,
                                            residue,
                                            q,
                                            std::get<pseudofermion_t::Wilson>(pf_hb_vec.field));
	break;
      default:
	CRASH("not supported");
	break;
      }
    
    //compute action
    const double action=
      pf_hb_vec.norm2();
    
    return action;
  }
  
  //gemerate all pseudofermions
  double generate_pseudofermions(std::vector<std::vector<pseudofermion_t>>& pf,
				 EoField<quad_su3>& conf,
				 const theory_pars_t& theory_pars,
				 const hmc_evol_pars_t& simul_pars,
				 const std::vector<rat_approx_t>& rat_appr,
				 std::vector<double>* factorActions)
  {
    //create pseudo-fermions and store action
    double pf_action=0;
    const std::vector<FermionFactor> factors=fermion_factors(theory_pars);
    if(factorActions)
      factorActions->assign(factors.size(),0);
    
    for(size_t ifactor=0;ifactor<factors.size();ifactor++)
      {
	const int iflav=factors[ifactor].flavour;
	const quark_content_t &q=theory_pars.quarks[iflav];
	
	for(size_t ipf=0;ipf<pf[ifactor].size();ipf++)
	  {
	    VERBOSITY_LV1_MASTER_PRINTF("Generating pseudofermion %zu/%zu for factor %zu/%zu of flavour %d/%d\n",
					ipf+1,pf[ifactor].size(),ifactor+1,factors.size(),iflav+1,theory_pars.nflavs());
	    double pf_action_flav;
	    if(is_exact_tmclov_factor(factors[ifactor],q,pf[ifactor].size()))
	      {
		pseudofermion_t eta(q.discretiz);
		eta.fill();
		generate_tmclov_exact_factor_pseudofermion(std::get<pseudofermion_t::Wilson>(pf[ifactor][ipf].field),
							     conf,
							     theory_pars.backfield[iflav],
							     factors[ifactor],
							     q,
							     simul_pars.pf_action_residue,
							     std::get<pseudofermion_t::Wilson>(eta.field));
		pf_action_flav=eta.norm2();
	      }
	    else
	      pf_action_flav=
		generate_pseudo_fermion(pf[ifactor][ipf],conf,theory_pars.backfield[iflav],rat_appr[nappr_per_quark*ifactor+RAT_APPR_PF_GEN],simul_pars.pf_action_residue,q);
	    pf_action+=pf_action_flav;
	    if(factorActions)
	      (*factorActions)[ifactor]+=pf_action_flav;
	  }
      }
    
    return pf_action;
  }
}
