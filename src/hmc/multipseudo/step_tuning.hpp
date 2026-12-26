#ifndef _STEP_TUNING_HPP
#define _STEP_TUNING_HPP

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

#include "routines/ios.hpp"

namespace nissa
{
  /// Block acceptance controller for the selected MD integrator
  struct StepTuning
  {
    /// Last absolute trajectory included in adaptation, zero disables it
    int until{500};
    
    /// Trajectories through this number are excluded
    int after{30};
    
    /// Requested mean Metropolis probability
    double target{0.80};
    
    /// Number of forward trajectories in each block
    int blockSize{25};
    
    /// Fraction of the logarithmic prediction applied
    double damping{0.75};
    
    /// Half-width of the acceptance dead band
    double tolerance{0.05};
    
    /// Largest multiplicative adjustment in either direction
    double maxFactor{1.2};
    
    /// Append-only human-readable tuning history
    std::string reportPath{"step_tuning_report.txt"};
    
    /// Samples accumulated at the current step count
    int samples{0};
    
    /// Sum of acceptance probabilities in the current block
    double probabilitySum{0};
    
    /// Outer step count given in the input, which a stored count can replace only if unchanged
    int inputSteps{0};
    
    /// Check arithmetic prerequisites when adaptation is enabled
    void validate() const
    {
      if(until>0 and (blockSize<=0 or not (target>0 and target<1)
                     or not (damping>0 and damping<=1)
                     or not (tolerance>=0 and tolerance<std::min(target,1-target))
                     or not (maxFactor>=1 and std::isfinite(maxFactor))))
        CRASH("Invalid step tuning parameters");
    }
    
    /// Report whether any input parameter differs from its default
    bool is_nonstandard() const
    {
      const StepTuning defaults{};
      
      return
        after!=defaults.after or
        until!=defaults.until or
        target!=defaults.target or
        blockSize!=defaults.blockSize or
        damping!=defaults.damping or
        tolerance!=defaults.tolerance or
        maxFactor!=defaults.maxFactor or
        reportPath!=defaults.reportPath;
    }
    
    /// Print changed input parameters, or every parameter when full is requested
    std::string get_str(const bool full=false) const
    {
      const StepTuning defaults{};
      std::ostringstream out;
      if(full or after!=defaults.after)
        out<<" "<<std::left<<std::setw(22)<<"TuneStepsAfter"<<" = "<<after<<"\n";
      
      if(full or until!=defaults.until)
        out<<" "<<std::left<<std::setw(22)<<"TuneStepsUntil"<<" = "<<until<<"\n";
      
      if(full or target!=defaults.target)
        out<<" "<<std::left<<std::setw(22)<<"TuneStepsTarget"<<" = "<<target<<"\n";
      
      if(full or blockSize!=defaults.blockSize)
        out<<" "<<std::left<<std::setw(22)<<"TuneStepsBlockSize"<<" = "<<blockSize<<"\n";
      
      if(full or damping!=defaults.damping)
        out<<" "<<std::left<<std::setw(22)<<"TuneStepsDamping"<<" = "<<damping<<"\n";
      
      if(full or tolerance!=defaults.tolerance)
        out<<" "<<std::left<<std::setw(22)<<"TuneStepsTolerance"<<" = "<<tolerance<<"\n";
      
      if(full or maxFactor!=defaults.maxFactor)
        out<<" "<<std::left<<std::setw(22)<<"TuneStepsMaxFactor"<<" = "<<maxFactor<<"\n";
      
      if(full or reportPath!=defaults.reportPath)
        out<<" "<<std::left<<std::setw(22)<<"TuneStepsReportPath"<<" = \""<<reportPath<<"\"\n";
      
      return out.str();
    }
    
    /// Update the step count using the integration scheme selected in the evolution settings
    template <typename EvolutionSettings>
    void update(EvolutionSettings& settings,
                const int trajectory,
                const double deltaH)
    {
      int& steps=settings.nmd_steps;
      const int order=settings.hessian_free?4:2;
      
      if(until>0 and trajectory>after and trajectory<=until)
        {
          probabilitySum+=(deltaH<=0)?1:std::exp(-deltaH);
          samples++;
          if(samples==blockSize)
            {
              const double acceptance=
		probabilitySum/samples;
              double factor=1;
              if(acceptance<target-tolerance or
		 acceptance>target+tolerance)
                {
                  if(acceptance<=0)
                    factor=maxFactor;
                  else if(acceptance>=1)
                    factor=1/maxFactor;
                  else
                    {
                      // Invert erfc on its positive branch by bisection
                      const auto inverse=
			[](const double probability)
                      {
                        double low=0,high=27;
                        for(int i=0;i<64;i++)
                          {
                            const double mid=(low+high)/2;
                            if(std::erfc(mid)>probability)
                              low=mid;
                            else
                              high=mid;
                          }
                        
                        return (low+high)/2;
                      };
                      factor=std::pow(inverse(acceptance)/inverse(target),damping/order);
                      factor=std::clamp(factor,1/maxFactor,maxFactor);
                    }
                }
              
              const int previous=steps;
              const double next=std::clamp(std::round(steps*factor),1.0,
                                          double(std::numeric_limits<int>::max()));
              steps=static_cast<int>(next);
              const std::string message=
                combine("Step tuning after trajectory %d: mean acceptance %.6f, target %.6f, NSteps %d -> %d\n",
                        trajectory,acceptance,target,previous,steps);
              MASTER_PRINTF("%s",message.c_str());
              FILE* report=open_file(reportPath,"a");
              master_fprintf(report,"%s",message.c_str());
              close_file(report);
              samples=0;
              probabilitySum=0;
            }
          
          if(trajectory==until)
            {
              samples=0;
              probabilitySum=0;
              const std::string message=
                combine("Step tuning finished at trajectory %d: NSteps %d\n",trajectory,steps);
              MASTER_PRINTF("%s",message.c_str());
              FILE* report=open_file(reportPath,"a");
              master_fprintf(report,"%s",message.c_str());
              close_file(report);
            }
        }
    }
  };
}

#endif
