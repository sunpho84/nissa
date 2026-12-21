#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include "hmc/fermions/rootst_eoimpr_quark_force.hpp"
#include "hmc/fermions/roottm_clov_eoimpr_quark_force.hpp"
#include "hmc/gauge/clover_det_force.hpp"
#include "hmc/hmc.hpp"
#include "hmc/multipseudo/quark_force.hpp"
#include "hmc/theory_pars.hpp"
#include "new_types/su3.hpp"
#include "operations/smearing/fsmear.hpp"
#include "routines/ios.hpp"
#include "threads/threads.hpp"

namespace nissa
{
  //Finish the computation multiplying for the conf and taking TA
  void compute_quark_force_finish_computation(EoField<quad_su3>& F,
					      const EoField<quad_su3>& conf)
  {
    for(int eo=0;eo<2;eo++)
      {
	PAR(0,
	    locVolh,
	    CAPTURE(eo,
		    TO_WRITE(F),
		    TO_READ(conf)),
	    ivol,
	    {
	      for(int mu=0;mu<NDIM;mu++)
		{
		  su3 temp;
		  unsafe_su3_prod_su3(temp,conf[eo][ivol][mu],F[eo][ivol][mu]);
		  unsafe_su3_traceless_anti_hermitian_part(F[eo][ivol][mu],temp);
		}
	    });
      }
  }
  
  //compute the quark force, without stouting reampping
  void compute_quark_force_no_stout_remapping(EoField<quad_su3>& F,
					      EoField<quad_su3>& conf,
					      const std::vector<std::vector<pseudofermion_t>>& pf,
					      const theory_pars_t& tp,
					      const std::vector<rat_approx_t>& appr,
					      const double residue,
					      const bool useSinglePrec)
  {
    //reset forces
    F.reset();
    
    for(int iflav=0;iflav<tp.nflavs();iflav++)
      {
	const quark_content_t &q=
	  tp.quarks[iflav];
	
	const EoField<quad_u1>& bf=
	  tp.backfield[iflav];
	const rat_approx_t& app=
	  appr[iflav*nappr_per_quark+RAT_APPR_QUARK_FORCE];
	
	for(size_t ipf=0;ipf<pf[iflav].size();ipf++)
	  {
	    VERBOSITY_LV2_MASTER_PRINTF("Computing quark force for flavour %d/%d, pseudofermion %zu/%zu\n",iflav+1,tp.nflavs(),ipf+1,pf[iflav].size());
	    
	    switch(q.discretiz)
	      {
	      case ferm_discretiz::ROOT_STAG:
		summ_the_rootst_eoimpr_quark_force(F,conf,std::get<pseudofermion_t::Stag>(pf[iflav][ipf].field),bf,app,residue,useSinglePrec);
		break;
	      case ferm_discretiz::ROOT_TM_CLOV:
		summ_the_roottm_clov_eoimpr_quark_force(F,
		                                      conf,
		                                      std::get<pseudofermion_t::Wilson>(pf[iflav][ipf].field),
		                                      bf,
		                                      app,
		                                      q,
		                                      residue);
		break;
	      default:
		CRASH("unknown discretization");
	      }
	  }
        
        if(q.discretiz==ferm_discretiz::ROOT_TM_CLOV and q.cSW!=0)
          add_clover_determinant_force(F,conf,bf,q);
      }
  }
  
  //take into account the stout remapping procedure
  void compute_quark_force(EoField<quad_su3>& F,
			   EoField<quad_su3>& conf,
			   std::vector<std::vector<pseudofermion_t>>& pf,
			   const theory_pars_t& physics,
			   const std::vector<rat_approx_t>& appr,
			   const double residue,
			   const bool useSinglePrec)
  {
    const int nlevls=physics.fsmear_pars.nlevels();
    
    //first of all we take care of the trivial case
    if(nlevls==0)
      compute_quark_force_no_stout_remapping(F,conf,pf,physics,appr,residue,useSinglePrec);
    else
      {
        FsmearStack stack(physics.fsmear_pars,conf);
        compute_quark_force_no_stout_remapping(F,stack.final_conf(),pf,physics,appr,residue,useSinglePrec);
        stack.remap(F);
      }
    
    compute_quark_force_finish_computation(F,conf);
    
    //print the intensity of the force
    // if(VERBOSITY_LV2)
    //   {
    // 	double norm=0;
    // 	for(int par=0;par<2;par++) norm+=double_vector_glb_norm2(F[par],locVolh);
    // 	MASTER_PRINTF("  Quark force average norm: %lg\n",sqrt(norm/glbVol));
    //   }
  }
}
