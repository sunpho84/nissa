#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#ifdef USE_TMLQCD
# include "base/tmLQCD_bridge.hpp"
#endif

#ifdef USE_QUDA
# include "base/quda_bridge.hpp"
#endif

#ifdef USE_DDALPHAAMG
# include "base/DDalphaAMG_bridge.hpp"
#endif

#include "base/multiGridParams.hpp"
#include "dirac_operators/tmclovD_eoprec/dirac_operator_tmclovD_eoprec.hpp"
#include "dirac_operators/tmclovQ/dirac_operator_tmclovQ.hpp"
#include "geometry/geometry_eo.hpp"
#include "geometry/geometry_mix.hpp"
#include "inverters/templates/cg_reliable_invert_template.hpp"
#include "inverters/twisted_clover/cg_invert_tmclovD_eoprec.hpp"
#include "inverters/twisted_mass/cg_invert_tmD_eoprec.hpp"
#include "new_types/su3_op.hpp"
#include "operations/su3_paths/clover_term.hpp"
#include "routines/ios.hpp"
#include "threads/threads.hpp"

#include "cg_64_invert_tmclovD_eoprec.hpp"

namespace nissa
{
  //Refers to the tmD_eoprec
  
  //invert Koo defined in equation (7)
  void inv_tmclovDkern_eoprec_square_eos_cg(OddField<spincolor>& sol,
					    std::optional<OddField<spincolor>> guess,
					    const EoField<quad_su3>& conf,
					    const double& kappa,
					    const AnisDopPars& anisDopPars,
					    const double& cSW,
					    const OddField<clover_term_t>& Cl_odd,
					    const EvnField<inv_clover_term_t>& invCl_evn,
					    const double& mass,
					    const int& nitermax,
					    const double& residue,
					    const OddField<spincolor>& source,
					    const bool useMixedPrec)
  {
    if(useMixedPrec)
      {
	if(guess)
	  CRASH("no guess in the mixed precision solver");
	if(anisDopPars.isAnis)
	  CRASH("no anisotropy in the mixed precision solver");
	
	OddField<spincolor> temp1("temp1",WITH_HALO);
	EvnField<spincolor> temp2("temp2",WITH_HALO);
	const ApplyTmclovDkernSquareFunctor<double> applyDouble(conf,kappa,Cl_odd,invCl_evn,mass,temp1,temp2);
	
	const auto singleConf=conf.fundCast<float>(WITH_HALO);
	const auto singleCl_odd=Cl_odd.fundCast<float>();
	const auto singleInvCl_evn=invCl_evn.fundCast<float>();
	OddField<SpinColor<float>> singleTemp1("single temp1",WITH_HALO);
	EvnField<SpinColor<float>> singleTemp2("single temp2",WITH_HALO);
	const ApplyTmclovDkernSquareFunctor<float> applySingle(singleConf,kappa,singleCl_odd,singleInvCl_evn,mass,singleTemp1,singleTemp2);
	
	cg_reliable_invert(sol,
			   UnshiftedOperator<ApplyTmclovDkernSquareFunctor<double>>{applyDouble},
			   UnshiftedOperator<ApplyTmclovDkernSquareFunctor<float>>{applySingle},
			   nitermax,
			   residue,
			   source);
      }
    else if(use_128_bit_precision)
      {
	CRASH("reimplement");
	//inv_tmclovDkern_eoprec_square_eos_cg_128(sol,guess,conf,kappa,cSW,Cl_odd,invCl_evn,mass,nitermax,residue,source);
      }
    else
      inv_tmclovDkern_eoprec_square_eos_cg_64(sol,guess,conf,kappa,anisDopPars,Cl_odd,invCl_evn,mass,nitermax,residue,source);
  }
  
  //Invert twisted clover operator using e/o preconditioning.
  void inv_tmclovD_cg_eoprec_native(LxField<spincolor>& solution_lx,
				    std::optional<OddField<spincolor>> guess_Koo,
				    const LxField<quad_su3>& conf_lx,
				    const double& kappa,
				    const AnisDopPars& anisDopPars,
				    const double& cSW,
				    const double& mass,
				    const int& nitermax,
				    const double& residue,
				    const LxField<spincolor>& source_lx,
				    const bool useMixedPrec)
  {
    // set_borders_invalid(conf_lx);
    // communicate_lx_quad_su3_borders(conf_lx);
    if(not use_eo_geom)
      CRASH("eo geometry needed to use cg_eoprec");
    
    LxField<clover_term_t> Cl_lx("Cl");
    clover_term(Cl_lx,cSW,conf_lx);
    
    LxField<inv_clover_term_t> invCl_lx("invCl");
    invert_twisted_clover_term(invCl_lx,mass,kappa,Cl_lx);
    
    //prepare the e/o split version of the source
    EoField<spincolor> source_eos("source_eos",WITH_HALO);
    split_lx_vector_into_eo_parts(source_eos,source_lx);
    
    //prepare the e/o split version of the solution
    EoField<spincolor> solution_eos("solution_eos",WITH_HALO);
    
    //prepare the e/o split version of the conf
    EoField<quad_su3> conf_eos("conf_eos",WITH_HALO);
    split_lx_vector_into_eo_parts(conf_eos,conf_lx);
    
    //prepare the e/o split version of the clover term
    OddField<clover_term_t> Cl_odd("Cl_odd");
    get_evn_or_odd_part_of_lx_vector(Cl_odd,Cl_lx,ODD_SITES);
    
    //prepare the e/o split version of the clover term
    EvnField<inv_clover_term_t> invCl_evn("invCl_evn");
    get_evn_or_odd_part_of_lx_vector(invCl_evn,invCl_lx,EVEN_SITES);
    
    ///////////////////////////////////// invert with e/o preconditioning ///////////////////////////////////
    
    //Equation (8.a)
    EvnField<spincolor> evnTemp("evnTemp",WITH_HALO);
    inv_tmclovDee_or_oo_eos(evnTemp,invCl_evn,false,source_eos.evenPart);
    
    //Equation (8.b)
    OddField<spincolor> varphi("varphi",WITH_HALO);
    inv_tmD_cg_eoprec_prepare_source(varphi,conf_eos,anisDopPars,evnTemp,source_eos.oddPart);
    
    //Equation (9) using solution_eos[EVN] as temporary vector
    OddField<spincolor> oddTemp("oddTemp",WITH_HALO);
    inv_tmclovDkern_eoprec_square_eos_cg(oddTemp,guess_Koo,conf_eos,kappa,anisDopPars,cSW,Cl_odd,invCl_evn,mass,nitermax,residue,varphi,useMixedPrec);
    if(guess_Koo) (*guess_Koo)=oddTemp; //if a guess was passed, return new one
    
    //Equation (10)
    tmclovDkern_eoprec_eos(solution_eos.oddPart,solution_eos.evenPart,conf_eos,kappa,anisDopPars,Cl_odd,invCl_evn,true,mass,oddTemp);
    
    //Equation (11)
    inv_tmD_cg_eoprec_almost_reco_sol(evnTemp,conf_eos,anisDopPars,solution_eos.oddPart,source_eos.evenPart);
    inv_tmclovDee_or_oo_eos(solution_eos.evenPart,invCl_evn,false,evnTemp);
    
    /////////////////////////// paste the e/o parts of the solution together and free ///////////////////
    
    paste_eo_parts_into_lx_vector(solution_lx,solution_eos);
    
    // //check for residual
    // LxField<spincolor> check_res("check_res",WITH_HALO);
    
    // //multiply by g5*D
    // apply_tmclovQ(check_res,conf_lx,kappa,Cl_lx,mass,solution_lx);
    
    // //remove g5 and take the difference with source
    // PAR(0,locVol,
    // 	CAPTURE(TO_WRITE(check_res),
    // 		TO_READ(source_lx)),ivol,
    //   {
    // 	const double mg5[2]={-1,1};
    // 	for(int high_low=0;high_low<2;high_low++)
    // 	  for(int id=high_low*NDIRAC/2;id<(high_low+1)*NDIRAC/2;id++)
    // 	    color_summ_the_prod_double(check_res[ivol][id],source_lx[ivol][id],mg5[high_low]);
    //   });
    
    // //compute residual and print
    // const double real_residue=check_res.norm2();
    // if(real_residue>residue*1.1)
    //   WARNING("preconditioned tmclovD solver, asked for residual: %lg, obtained %lg\n\n",residue,real_residue);
  }
  
  bool tmclov_multigrid_available(const double& mass)
  {
#ifdef USE_QUDA
    return use_quda and multiGrid::checkIfMultiGridAvailableAndRequired(mass);
#else
    return false;
#endif
  }
  
  bool inv_tmclovDkern_eoprec_with_multigrid(OddField<spincolor>& sol,
					     const EoField<quad_su3>& conf,
					     const double& kappa,
					     const double& cSW,
					     const double& mass,
					     const double& residue,
					     const OddField<spincolor>& source,
					     const ChronoHistory& chrono)
  {
    if(not tmclov_multigrid_available(mass))
      return false;
    
    // The clover term of the residue check needs the edges
    LxField<quad_su3> conf_lx("conf_lx",WITH_HALO_EDGES);
    paste_eo_parts_into_lx_vector(conf_lx,conf);
    
    // With the source (0,gamma5*v), the odd part of the solution of the full operator is
    // K_+^-1*v, see Eqs. 8-10 of the native solver
    EoField<spincolor> source_eos("source_eos",WITH_HALO);
    source_eos.evenPart.reset();
    OddField<spincolor>& oddSource=
      source_eos.oddPart;
    PAR(0,locVolh,
	CAPTURE(TO_WRITE(oddSource),
		TO_READ(source)),
	iEo,
	{
	  for(int id=0;id<NDIRAC/2;id++)
	    for(int ic=0;ic<NCOL;ic++)
	      for(int ri=0;ri<2;ri++)
		{
		  oddSource[iEo][id][ic][ri]=+source[iEo][id][ic][ri];
		  oddSource[iEo][id+NDIRAC/2][ic][ri]=-source[iEo][id+NDIRAC/2][ic][ri];
		}
	});
    
    LxField<spincolor> source_lx("source_lx",WITH_HALO);
    paste_eo_parts_into_lx_vector(source_lx,source_eos);
    
    LxField<spincolor> solution_lx("solution_lx",WITH_HALO);
    inv_tmclovD_cg_eoprec(solution_lx,std::nullopt,conf_lx,kappa,AnisDopPars{},cSW,mass,1000000,residue,source_lx,false,chrono);
    
    EoField<spincolor> solution_eos("solution_eos",WITH_HALO);
    split_lx_vector_into_eo_parts(solution_eos,solution_lx);
    sol=solution_eos.oddPart;
    
    return true;
  }
  
  bool inv_tmclovDkern_eoprec_square_with_multigrid(OddField<spincolor>& sol,
						    const EoField<quad_su3>& conf,
						    const double& kappa,
						    const double& cSW,
						    const double& mass,
						    const double& residue,
						    const OddField<spincolor>& source,
						    const ChronoHistoryPair& chrono)
  {
    if(not tmclov_multigrid_available(mass))
      return false;
    
    // K_- is K_+ at -mass, and (K_+*K_-)^-1=K_-^-1*K_+^-1
    inv_tmclovDkern_eoprec_with_multigrid(sol,conf,kappa,cSW,mass,residue,source,chrono[0]);
    inv_tmclovDkern_eoprec_with_multigrid(sol,conf,kappa,cSW,-mass,residue,sol,chrono[1]);
    
    return true;
  }
  
  void inv_tmclovD_cg_eoprec(LxField<spincolor>& solution_lx,
			     std::optional<OddField<spincolor>> guess_Koo,
			     const LxField<quad_su3>& conf_lx,
			     const double& kappa,
			     const AnisDopPars& anisDopPars,
			     const double& cSW,
			     const double& mass,
			     const int& nitermax,
			     const double& targResidue,
			     const LxField<spincolor>& source_lx,
			     const bool useMixedPrec,
			     const ChronoHistory& chrono)
  {
    /// Keep track of convergence
    bool solved=false;
    
#ifdef USE_QUDA
    if(use_quda and not solved and not (anisDopPars.isAnis))
      {
	const double call_time=take_time();
	solved=quda_iface::solve_tmD(solution_lx,conf_lx,kappa,cSW,mass,nitermax,targResidue,source_lx,chrono);
	if(quda_iface::print_routine_quda_messages())
	  MASTER_PRINTF("calling quda to solve took %lg s\n",take_time()-call_time);
      }
#endif
    
#ifdef USE_DDALPHAAMG
    if(multiGrid::checkIfMultiGridAvailableAndRequired(mass) and not solved)
      {
	if(source_lx.spaceTimeLayout!=SpaceTimeLayout::CPU)
	  CRASH("wrong layout");
	
	const double call_time=take_time();
	solved=DD::solve((spincolor*)solution_lx.getPtr<MemorySpace::CPU>(),
			 conf_lx,
			 kappa,cSW,mass,targResidue,(spincolor*)source_lx.getPtr<MemorySpace::CPU>());
	MASTER_PRINTF("calling DDalphaAMG to solve took %lg s\n",take_time()-call_time);
      }
#endif
    
    if(not solved)
      inv_tmclovD_cg_eoprec_native(solution_lx,guess_Koo,conf_lx,kappa,anisDopPars,cSW,mass,nitermax,targResidue,source_lx,useMixedPrec);
    
    if(check_inversion_residue)
      {
	double check_time=take_time();
	LxField<spincolor> residueVec("residueVec");
	LxField<clover_term_t> Cl("Cl");
	clover_term(Cl,cSW,conf_lx);
	apply_tmclovQ(residueVec,conf_lx,kappa,anisDopPars,Cl,mass,solution_lx);
	
	PAR(0,locVol,
	    CAPTURE(TO_WRITE(residueVec)),ivol,
	    {
	      unsafe_dirac_prod_spincolor(residueVec[ivol],base_gamma[5],residueVec[ivol]);
	    });
	
	residueVec-=source_lx;
	
	/// Residue L2 norm
	const double residueNorm2=
	  residueVec.norm2();
	
	/// Source L2 norm
	const double sourceNorm2=
	  source_lx.norm2();
	
	const double residue=
	  residueNorm2/sourceNorm2;
	
	MASTER_PRINTF(" Check solution, source norm2: %lg, residue: %lg, target one: %lg checked in %lg s\n",
		      sourceNorm2,residue,targResidue,take_time()-check_time);
	
	double ref;
	if(targResidue<1e-29)
	  {
	    ref=pow(10,-inversion_residue_heavy_qualify_odg)*sqrt(10*glbVol*sizeof(spincolor)/sizeof(double));
	    MASTER_PRINTF("  Heavy-quark residue, comparing with absolute threshold %lg\n",ref);
	  }
	else
	  {
	    ref=targResidue*pow(10,inversion_residue_threshold_odg);
	    MASTER_PRINTF("  Comparing with %d orders larger residue: %lg\n",inversion_residue_threshold_odg,ref);
	  }
	
	if(residue>ref)
	  {
	    const char* txt=
	      "residue is larger than threshold";
	    
	    if(check_inversion_residue>1)
	      CRASH("%s",txt);
	    else
	      WARNING("%s",txt);
	  }
	else
 	  MASTER_PRINTF(GREEN_HIGHLIGHT "    Inversion passed the residue check " DO_NOT_HIGHLIGHT "\n");
      }
  }
}
