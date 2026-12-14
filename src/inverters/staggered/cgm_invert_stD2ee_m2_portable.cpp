#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <optional>

#include "dirac_operators/stD/dirac_operator_stD.hpp"
#include "inverters/staggered/cg_invert_stD2ee_m2.hpp"
#include "inverters/templates/cgm_invert_template_threaded.hpp"

#include "cgm_invert_stD2ee_m2_portable.hpp"

namespace nissa
{
  namespace internal
  {
    /// Solve all shifted systems in FP64
    void inv_stD2ee_m2_cgm_portable_double(std::vector<EvnField<color>>& solutions,
					  const EoField<quad_su3>& conf,
					  const std::vector<double>& poles,
					  const int maxIterations,
					  const double residue,
					  const EvnField<color>& source)
    {
      OddField<color> temp("temp",WITH_HALO);
      const ApplyStD2eeM2Functor<double> apply(conf,temp);
      cgm_invert(solutions,poles,apply,maxIterations,std::vector<double>(poles.size(),residue),source);
    }
    
    /// Solve in FP32 and copy the provisional solutions to FP64 before releasing the workspace
    void inv_stD2ee_m2_cgm_portable_single(std::vector<EvnField<color>>& solutions,
					  const EoField<quad_su3>& conf,
					  const std::vector<double>& poles,
					  const int maxIterations,
					  const double residue,
					  const EvnField<color>& source)
    {
      const auto singleConf=conf.fundCast<float>(WITH_HALO);
      const auto singleSource=source.fundCast<float>();
      std::vector<EvnField<Color<float>>> singleSolutions(poles.size(),{"single staggered solution"});
      OddField<Color<float>> temp("single staggered operator temporary",WITH_HALO);
      
      // Use the lightest shifted operator as the common system
      const double lowestPole=*std::min_element(poles.begin(),poles.end());
      std::vector<double> shifts=poles;
      for(double& shift : shifts)
	shift-=lowestPole;
      
      const ApplyStD2eeM2Functor<float> apply(singleConf,temp,lowestPole);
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
    
    /// Verify and correct the shifted systems using the original FP64 operator
    RefinementReport refine_stD2ee_m2_cgm_portable(std::vector<EvnField<color>>& solutions,
						       const EoField<quad_su3>& conf,
						       const std::vector<double>& poles,
						       const int maxIterations,
						       const double residue,
						       const EvnField<color>& source)
    {
      const double sourceNorm2=source.norm2();
      EvnField<color> residual("staggered true residual");
      OddField<color> temp("staggered operator temporary",WITH_HALO);
      RefinementReport report;
      for(size_t i=0;i<poles.size();i++)
	{
	  const double pole=poles[i];
	  auto& sol=solutions[i];
	  const auto computeResidue=[&]()
	  {
	    apply_stD2ee_m2(residual,conf,temp,pole,sol);
	    residual-=source;
	    return residual.norm2()/sourceNorm2;
	  };
	  
	  double trueResidue=computeResidue();
	  if(trueResidue>residue and std::isfinite(trueResidue))
	    {
	      const double start=take_time();
	      // Solve A times the correction = A*x-b, then subtract it from x
	      EvnField<color> correction("staggered solution correction",WITH_HALO);
	      const std::optional<EvnField<color>> guess;
	      const double correctionResidue=0.8*residue/trueResidue;
	      inv_stD2ee_m2_cg(correction,guess,conf,pole,maxIterations,correctionResidue,residual);
	      sol-=correction;
	      report.correctionTime+=take_time()-start;
	      trueResidue=computeResidue();
	      report.corrected++;
	    }
	  
	  if(not std::isfinite(trueResidue) or trueResidue>residue)
	    CRASH("Staggered CGM pole %zu (%lg) has squared relative residue %lg, target %lg",
		  i,pole,trueResidue,residue);
	  
	  report.maxResidue=std::max(report.maxResidue,trueResidue);
	}
      
      return report;
    }
  }
  
  void inv_stD2ee_m2_cgm_portable_run_hm_up_to_comm_prec(std::vector<EvnField<color>>& solutions,
						       const EoField<quad_su3>& conf,
						       const std::vector<double>& poles,
						       const int maxIterations,
						       const double residue,
						       const EvnField<color>& source,
						       const bool useSinglePrec)
  {
    if(not poles.empty())
      {
	using namespace internal;
	
	if(useSinglePrec)
	  {
	    const double start=take_time();
	    inv_stD2ee_m2_cgm_portable_single(solutions,conf,poles,maxIterations,residue,source);
	    const double refinementStart=take_time();
	    const auto report=
	      refine_stD2ee_m2_cgm_portable(solutions,conf,poles,maxIterations,residue,source);
	    const double end=take_time();
	    const double provisionalTime=refinementStart-start;
	    const double verificationTime=end-refinementStart-report.correctionTime;
	    
	    mixedForceTiming.provisional.calls++;
	    mixedForceTiming.provisional.seconds+=provisionalTime;
	    mixedForceTiming.verification.calls++;
	    mixedForceTiming.verification.seconds+=verificationTime;
	    mixedForceTiming.correction.calls+=report.corrected;
	    mixedForceTiming.correction.seconds+=report.correctionTime;
	    
	    VERBOSITY_LV2_MASTER_PRINTF("Single-precision force solve: %zu poles, %d corrected in double, max squared relative residue %.8g (target %.8g)\n",
					poles.size(),report.corrected,report.maxResidue,residue);
	    VERBOSITY_LV2_MASTER_PRINTF("Force solve time: %.6f s total, %.6f s FP32 solve and conversion, %.6f s FP64 verification and workspace, %.6f s FP64 correction\n",
					end-start,provisionalTime,verificationTime,report.correctionTime);
	  }
	else
	  inv_stD2ee_m2_cgm_portable_double(solutions,conf,poles,maxIterations,residue,source);
      }
  }
}
