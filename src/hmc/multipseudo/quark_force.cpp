#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <optional>

#include "base/bench.hpp"
#include "base/chrono_history.hpp"
#include "hmc/fermions/rootst_eoimpr_quark_force.hpp"
#include "hmc/fermions/roottm_clov_eoimpr_quark_force.hpp"
#include "hmc/fermions/tmclov_exact_factors.hpp"
#include "hmc/hmc.hpp"
#include "hmc/multipseudo/fermion_factors.hpp"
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
					      const std::vector<double>& residues,
					      const std::vector<int>& chronoMaxDims,
					      const bool useMixedPrec,
					      const int level,
					      std::vector<FactorForceStatistics>* statistics,
					      std::map<size_t,EoField<quad_su3>>* contributions)
  {
    //reset forces
    F.reset();
    
    const auto factors=fermion_factors(tp);
    if(statistics)
      statistics->resize(factors.size());
    
    if(residues.size()!=factors.size())
      CRASH("%zu force residues for %zu determinant factors",residues.size(),factors.size());
    
    if(not chronoMaxDims.empty() and chronoMaxDims.size()!=factors.size())
      CRASH("%zu chrono dimensions for %zu determinant factors",chronoMaxDims.size(),factors.size());
    
    for(size_t ifactor=0;ifactor<factors.size();ifactor++)
      {
	const FermionFactor& factor=
	  factors[ifactor];
	
	if(level>=0 and factor.level!=level)
	  continue;
	
	// Keep the force accumulated so far, to isolate the contribution of the factor
	const double snapshotStart=statistics?take_time():0;
	if(contributions)
	  contributions->try_emplace(ifactor,"factor_force").first->second=F;
	
	const double start=statistics?take_time():0;
	const int64_t doubleIterations=solverIterations<double>;
	const int64_t singleIterations=solverIterations<float>;
	
	const double factorResidue=
	  residues[ifactor];
	
	for(size_t ipf=0;ipf<pf[ifactor].size();ipf++)
	  {
	    const int iflav=factor.flavour;
	    const quark_content_t &q=
	      tp.quarks[iflav];
	    const EoField<quad_u1>& bf=
	      tp.backfield[iflav];
	    const rat_approx_t& app=
	      appr[ifactor*nappr_per_quark+RAT_APPR_QUARK_FORCE];
	    
	    // Identify the factor whose solver iterations follow: its shifts set the cost
	    const std::string determinant=
	      factor.twisted?
	      (factor.ratio?
	       combine("det[A(%lg)/A(%lg)]",factor.massNum,factor.massDen):
	       combine("det A(%lg)",factor.massNum)):
	      (factor.ratio?
	       combine("det[(A+%lg)/(A+%lg)]",factor.shiftNum,factor.shiftDen):
	       combine("det(A+%lg)",factor.shiftNum));
	    const std::string poles=
	      (app.degree()==1)?
	      combine("pole %lg",app.poles[0]):
	      combine("%d poles from %lg",app.degree(),app.poles[0]);
	    VERBOSITY_LV1_MASTER_PRINTF("Quark force of level %d, factor %zu/%zu: flavour %s, %s, %s, residue %lg, pseudofermion %zu/%zu\n",
					factor.level,ifactor+1,factors.size(),q.name.c_str(),determinant.c_str(),poles.c_str(),
					factorResidue,ipf+1,pf[ifactor].size());
	    
	    switch(q.discretiz)
	      {
	      case ferm_discretiz::ROOT_STAG:
		summ_the_rootst_eoimpr_quark_force(F,conf,std::get<pseudofermion_t::Stag>(pf[ifactor][ipf].field),bf,app,factorResidue,useMixedPrec);
		break;
	      case ferm_discretiz::ROOT_TM_CLOV:
		// The even-even clover determinant enters once per flavour
		if(is_exact_tmclov_factor(factor,q,pf[ifactor].size()))
		  summ_the_tmclov_exact_factor_force(F,
						     conf,
						     std::get<pseudofermion_t::Wilson>(pf[ifactor][ipf].field),
						     bf,
						     factor,
						     q,
						     factorResidue,
						     factor.carriesCloverDeterminant and ipf==0,
						     useMixedPrec,
						     chrono_histories_of_factor(ifactor,ipf,chronoMaxDims.empty()?0:chronoMaxDims[ifactor]));
		else
		  summ_the_roottm_clov_eoimpr_quark_force(F,
		  					conf,
		  					std::get<pseudofermion_t::Wilson>(pf[ifactor][ipf].field),
		  					bf,
		  					app,
		  					q,
		  					factorResidue,
		  					factor.carriesCloverDeterminant and ipf==0,
		  					useMixedPrec);
		break;
	      default:
		CRASH("unknown discretization");
	      }
	  }
	
	if(statistics)
	  {
	    FactorForceStatistics& factorStatistics=
	      (*statistics)[ifactor];
	    factorStatistics.evaluations++;
	    factorStatistics.seconds+=take_time()-start;
	    factorStatistics.doubleIterations+=solverIterations<double>-doubleIterations;
	    factorStatistics.singleIterations+=solverIterations<float>-singleIterations;
	    
	    if(contributions)
	      {
		// Subtract the force preceding the factor
		const double differenceStart=take_time();
		EoField<quad_su3>& contribution=
		  contributions->at(ifactor);
		contribution-=F;
		contribution*=-1.0;
		factorStatistics.force.diagnosticTime+=take_time()-differenceStart+start-snapshotStart;
	      }
	  }
      }
  }
  
  void project_smeared_quark_force(EoField<quad_su3>& F,
                                   const EoField<quad_su3>& conf,
                                   FsmearStack* stack)
  {
    if(stack)
      stack->remap(F);
    
    compute_quark_force_finish_computation(F,conf);
  }
  
  //take into account the stout remapping procedure
  void compute_quark_force(EoField<quad_su3>& F,
			   EoField<quad_su3>& conf,
			   std::vector<std::vector<pseudofermion_t>>& pf,
			   const theory_pars_t& physics,
			   const std::vector<rat_approx_t>& appr,
			   const std::vector<double>& residues,
			   const std::vector<int>& chronoMaxDims,
			   const bool useMixedPrec,
			   const int level,
			   std::vector<FactorForceStatistics>* statistics,
			   const bool sampleNorms,
			   FsmearStack* sharedStack,
			   const bool project)
  {
    if(not project and statistics)
      CRASH("The statistics of the factors need the projected force");
    
    // Factors entering this force: one alone has the whole force, measured without its contribution
    std::vector<size_t> active;
    const auto factors=fermion_factors(physics);
    for(size_t ifactor=0;ifactor<factors.size();ifactor++)
      if(level<0 or factors[ifactor].level==level)
	active.push_back(ifactor);
    
    // Unprojected contributions of the factors, kept only to sample their norms
    std::map<size_t,EoField<quad_su3>> contributions;
    auto* sampled=
      (statistics and sampleNorms and active.size()>1)?&contributions:nullptr;
    
    // The smearing is built here unless shared with other forces at the same gauge configuration
    std::optional<FsmearStack> ownStack;
    FsmearStack* stack=sharedStack;
    if(stack==nullptr and physics.fsmear_pars.nlevels()>0)
      stack=&ownStack.emplace(physics.fsmear_pars,conf);
    
    compute_quark_force_no_stout_remapping(F,stack?stack->final_conf():conf,pf,physics,appr,residues,chronoMaxDims,useMixedPrec,level,statistics,sampled);
    if(not project)
      return;
    
    project_smeared_quark_force(F,conf,stack);
    
    // Project each contribution as the total force, which is left untouched
    for(auto& [ifactor,contribution] : contributions)
      {
        const double start=take_time();
        if(stack)
          stack->remap(contribution);
        compute_quark_force_finish_computation(contribution,conf);
        
        const double norm2=
          contribution.norm2();
        (*statistics)[ifactor].force.add(norm2,0,take_time()-start);
      }
    
    if(statistics and sampleNorms and active.size()==1)
      {
        const double start=take_time();
        const double norm2=
          F.norm2();
        (*statistics)[active.front()].force.add(norm2,0,take_time()-start);
      }
    
    //print the intensity of the force
    // if(VERBOSITY_LV2)
    //   {
    // 	double norm=0;
    // 	for(int par=0;par<2;par++) norm+=double_vector_glb_norm2(F[par],locVolh);
    // 	MASTER_PRINTF("  Quark force average norm: %lg\n",sqrt(norm/glbVol));
    //   }
  }
}
