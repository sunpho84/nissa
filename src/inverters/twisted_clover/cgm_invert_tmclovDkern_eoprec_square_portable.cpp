#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <optional>

#include "dirac_operators/tmclovD_eoprec/dirac_operator_tmclovD_eoprec.hpp"
#include "inverters/templates/cg_invert_template_threaded.hpp"
#include "inverters/templates/cgm_invert_template_threaded.hpp"

#include "cgm_invert_tmclovDkern_eoprec_square_portable.hpp"

namespace nissa
{
  namespace internal
  {
    /// Solve all shifted systems in FP64
    void inv_tmclovDkern_eoprec_square_cgm_portable_double(std::vector<OddField<spincolor>>& solutions,
							   const EoField<quad_su3>& conf,
							   const double kappa,
							   const OddField<clover_term_t>& Cl_odd,
							   const EvnField<inv_clover_term_t>& invCl_evn,
							   const double mu,
							   const std::vector<double>& poles,
							   const int maxIterations,
							   const double residue,
							   const OddField<spincolor>& source)
    {
      OddField<spincolor> temp1("temp1",WITH_HALO);
      EvnField<spincolor> temp2("temp2",WITH_HALO);
      const ApplyTmclovDkernSquareFunctor<double> apply(conf,kappa,Cl_odd,invCl_evn,mu,temp1,temp2);
      cgm_invert(solutions,poles,apply,maxIterations,std::vector<double>(poles.size(),residue),source);
    }
    
    /// Solve in FP32 and copy the provisional solutions to FP64 before releasing the workspace
    void inv_tmclovDkern_eoprec_square_cgm_portable_single(std::vector<OddField<spincolor>>& solutions,
							   const EoField<quad_su3>& conf,
							   const double kappa,
							   const OddField<clover_term_t>& Cl_odd,
							   const EvnField<inv_clover_term_t>& invCl_evn,
							   const double mu,
							   const std::vector<double>& poles,
							   const int maxIterations,
							   const double residue,
							   const OddField<spincolor>& source)
    {
      const auto singleConf=conf.fundCast<float>(WITH_HALO);
      const auto singleCl_odd=Cl_odd.fundCast<float>();
      const auto singleInvCl_evn=invCl_evn.fundCast<float>();
      const auto singleSource=source.fundCast<float>();
      std::vector<OddField<SpinColor<float>>> singleSolutions(poles.size(),{"single twisted-clover solution"});
      OddField<SpinColor<float>> temp1("single twisted-clover operator temporary 1",WITH_HALO);
      EvnField<SpinColor<float>> temp2("single twisted-clover operator temporary 2",WITH_HALO);
      
      // Use the lightest shifted operator as the common system
      const double lowestPole=*std::min_element(poles.begin(),poles.end());
      std::vector<double> shifts=poles;
      for(double& shift : shifts)
	shift-=lowestPole;
      
      const ApplyTmclovDkernSquareFunctor<float> apply(singleConf,kappa,singleCl_odd,singleInvCl_evn,mu,temp1,temp2,lowestPole);
      cgm_invert(singleSolutions,shifts,apply,maxIterations,std::vector<double>(poles.size(),residue),singleSource,false);
      for(size_t i=0;i<poles.size();i++)
	solutions[i]=singleSolutions[i];
    }
    
    /// Diagnostics from checking and correcting the FP32 solutions in FP64
    struct RefinementReport
    {
      /// Number of poles requiring correction
      int corrected{0};
      
      /// Largest squared relative residual after refinement
      double maxResidue{0};
      
      /// Time spent preparing, solving and applying the corrections
      double correctionTime{0};
    };
    
    /// Single-argument view of the shifted operator for the CG
    ///
    /// Declared at namespace scope: nvcc refuses a function-local type in the solver device lambdas
    struct ApplyShiftedTmclovDkernSquare
    {
      /// Operator including the pole
      const ApplyTmclovDkernSquareFunctor<double>& apply;
      
      /// Callable
      void operator()(OddField<spincolor>& out,
		      const OddField<spincolor>& in) const
      {
	apply(out,0.0,in);
      }
    };
    
    /// Verify and correct the shifted systems using the original FP64 operator
    RefinementReport refine_tmclovDkern_eoprec_square_cgm_portable(std::vector<OddField<spincolor>>& solutions,
								   const EoField<quad_su3>& conf,
								   const double kappa,
								   const OddField<clover_term_t>& Cl_odd,
								   const EvnField<inv_clover_term_t>& invCl_evn,
								   const double mu,
								   const std::vector<double>& poles,
								   const int maxIterations,
								   const double residue,
								   const OddField<spincolor>& source)
    {
      const double sourceNorm2=source.norm2();
      OddField<spincolor> residual("twisted-clover true residual");
      OddField<spincolor> temp1("twisted-clover operator temporary 1",WITH_HALO);
      EvnField<spincolor> temp2("twisted-clover operator temporary 2",WITH_HALO);
      RefinementReport report;
      for(size_t i=0;i<poles.size();i++)
	{
	  const ApplyTmclovDkernSquareFunctor<double> apply(conf,kappa,Cl_odd,invCl_evn,mu,temp1,temp2,poles[i]);
	  auto& sol=solutions[i];
	  const auto computeResidue=
	    [&]()
	    {
	      apply(residual,0.0,sol);
	      residual-=source;
	      
	      return residual.norm2()/sourceNorm2;
	    };
	  
	  double trueResidue=computeResidue();
	  if(trueResidue>residue and std::isfinite(trueResidue))
	    {
	      const double start=take_time();
	      // Solve the shifted system times the correction = A*x-b, then subtract it from x
	      OddField<spincolor> correction("twisted-clover solution correction",WITH_HALO);
	      const double correctionResidue=0.8*residue/trueResidue;
	      cg_invert(correction,
			std::optional<OddField<spincolor>>{},
			ApplyShiftedTmclovDkernSquare{apply},
			maxIterations,
			correctionResidue,
			residual);
	      sol-=correction;
	      report.correctionTime+=take_time()-start;
	      trueResidue=computeResidue();
	      report.corrected++;
	    }
	  
	  if(not std::isfinite(trueResidue) or trueResidue>residue)
	    CRASH("Twisted-clover CGM pole %zu (%lg) has squared relative residue %lg, target %lg",
		  i,poles[i],trueResidue,residue);
	  
	  report.maxResidue=std::max(report.maxResidue,trueResidue);
	}
      
      return report;
    }
  }
  
  void inv_tmclovDkern_eoprec_square_cgm_portable_run_hm_up_to_comm_prec(std::vector<OddField<spincolor>>& solutions,
									  const EoField<quad_su3>& conf,
									  const double kappa,
									  const OddField<clover_term_t>& Cl_odd,
									  const EvnField<inv_clover_term_t>& invCl_evn,
									  const double mu,
									  const std::vector<double>& poles,
									  const int maxIterations,
									  const double residue,
									  const OddField<spincolor>& source,
									  const bool useSinglePrec)
  {
    if(not poles.empty())
      {
	using namespace internal;
	
	if(useSinglePrec)
	  {
	    const double start=take_time();
	    inv_tmclovDkern_eoprec_square_cgm_portable_single(solutions,conf,kappa,Cl_odd,invCl_evn,mu,poles,maxIterations,residue,source);
	    const double refinementStart=take_time();
	    const auto report=
	      refine_tmclovDkern_eoprec_square_cgm_portable(solutions,conf,kappa,Cl_odd,invCl_evn,mu,poles,maxIterations,residue,source);
	    const double end=take_time();
	    const double provisionalTime=refinementStart-start;
	    const double verificationTime=end-refinementStart-report.correctionTime;
	    
	    mixedForceTiming.provisional.calls++;
	    mixedForceTiming.provisional.seconds+=provisionalTime;
	    mixedForceTiming.verification.calls++;
	    mixedForceTiming.verification.seconds+=verificationTime;
	    mixedForceTiming.correction.calls+=report.corrected;
	    mixedForceTiming.correction.seconds+=report.correctionTime;
	    
	    VERBOSITY_LV2_MASTER_PRINTF("Single-precision twisted-clover force solve: %zu poles, %d corrected in double, max squared relative residue %.8g (target %.8g)\n",
					poles.size(),report.corrected,report.maxResidue,residue);
	    VERBOSITY_LV2_MASTER_PRINTF("Force solve time: %.6f s total, %.6f s FP32 solve and conversion, %.6f s FP64 verification and workspace, %.6f s FP64 correction\n",
					end-start,provisionalTime,verificationTime,report.correctionTime);
	  }
	else
	  inv_tmclovDkern_eoprec_square_cgm_portable_double(solutions,conf,kappa,Cl_odd,invCl_evn,mu,poles,maxIterations,residue,source);
      }
  }
}
