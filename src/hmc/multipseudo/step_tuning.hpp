#ifndef _STEP_TUNING_HPP
#define _STEP_TUNING_HPP

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "hmc/multipseudo/force_diagnostics.hpp"
#include "routines/ios.hpp"
#include "routines/mpi_routines.hpp"

namespace nissa
{
  /// Energy violations and costs of the levels, summed over the measured trajectories
  ///
  /// The levels are the fermion ones, outermost first, then the gauge one. The sums are carried over the
  /// tuning blocks with a decaying weight, the normalization of the violations making them independent of
  /// the step counts
  struct StepTuningForces
  {
    /// Weighted number of measured trajectories summed
    double samples{0};
    
    /// Squared energy violation of each level times N^4, N being its total number of steps
    ///
    /// The violation of a second order integrator scales as 1/N^2, so that each term estimates the same
    /// coefficient K, whatever the counts of the trajectory
    std::vector<double> violation;
    
    /// Seconds per step of each level
    std::vector<double> cost;
    
    /// Clear the sums, sized for the given number of levels
    void reset(const size_t nLevels)
    {
      samples=0;
      violation.assign(nLevels,0);
      cost.assign(nLevels,0);
    }
    
    /// Multiply all the sums by the given weight, to forget the older trajectories
    void decay(const double weight)
    {
      samples*=weight;
      for(double& v : violation)
        v*=weight;
      for(double& c : cost)
        c*=weight;
    }
    
    /// Add the diagnostics of one trajectory, integrated with the given total steps of each level
    void add(const ForceDiagnostics& diagnostics,
             const std::vector<FermionFactor>& factors,
             const std::vector<double>& steps)
    {
      const size_t nLevels=steps.size();
      if(violation.size()!=nLevels)
        reset(nLevels);
      
      if(diagnostics.levelEnergyViolation.size()==nLevels and diagnostics.gauge.samples>0 and diagnostics.factors.size()==factors.size())
        {
          // Each call of a level evaluates all its factors, so the calls are counted once per level
          std::vector<double> seconds(nLevels,0);
          std::vector<int> calls(nLevels,0);
          double factorSeconds=0;
          for(size_t i=0;i<factors.size();i++)
            {
              const FactorForceStatistics& factor=
                diagnostics.factors[i];
              const size_t level=
                factors[i].level;
              seconds[level]+=factor.seconds;
              factorSeconds+=factor.seconds;
              calls[level]=std::max(calls[level],factor.evaluations);
            }
          
          // Smearing and remapping, outside the factors, are shared among the calls of the fermion levels
          int totalCalls=0;
          for(size_t l=0;l+1<nLevels;l++)
            totalCalls+=calls[l];
          
          if(totalCalls>0)
            {
              const double overhead=
                std::max(0.0,diagnostics.fermion.forceTime-factorSeconds)/totalCalls;
              for(size_t l=0;l+1<nLevels;l++)
                seconds[l]+=overhead*calls[l];
            }
          seconds[nLevels-1]=diagnostics.gauge.forceTime;
          
          for(size_t l=0;l<nLevels;l++)
            {
              const double e=
                diagnostics.levelEnergyViolation[l];
              violation[l]+=e*e*std::pow(steps[l],4);
              cost[l]+=seconds[l]/steps[l];
            }
          samples++;
        }
    }
  };
  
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
    
    /// Whether the nested step counts and the gauge substeps are balanced on the measured energy violations
    bool levels{false};
    
    /// Nested step counts given in the input
    std::vector<int> inputNested;
    
    /// Gauge substeps given in the input
    int inputSubsteps{0};
    
    /// Energy violations of the measured trajectories, used when balancing the levels
    StepTuningForces forces;
    
    /// Weight of the measured trajectories of the past blocks at each rebalance
    ///
    /// A single level estimated on the 3-4 measured trajectories of a block is uncertain by about 40%,
    /// enough to make the counts oscillate; keeping half of the past brings the effective samples to twice
    /// the ones of a block
    static constexpr double forcesMemory=0.5;
    
    /// Weighted number of measured trajectories needed to rebalance the levels
    static constexpr double minForcesSamples=6;
    
    /// Largest factor by which the total steps of a level change in one rebalance
    ///
    /// The model of the violations scales as 1/N^4 only for small steps, so that a long jump lands where
    /// it does not hold
    static constexpr double levelMaxFactor=2;
    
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
        reportPath!=defaults.reportPath or
        levels!=defaults.levels;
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
      
      if(full or levels!=defaults.levels)
        out<<" "<<std::left<<std::setw(22)<<"TuneStepsLevels"<<" = "<<levels<<"\n";
      
      return out.str();
    }
    
    /// Restart state: effective counts, partial block, input counts they were tuned from, energy violation sums
    ///
    /// The first four fields keep the format of earlier versions, which wrote only those
    template <typename EvolutionSettings>
    std::string state(const EvolutionSettings& settings) const
    {
      std::ostringstream out;
      out<<std::setprecision(17)<<settings.nmd_steps<<" "<<samples<<" "<<probabilitySum<<" "<<inputSteps;
      out<<" "<<settings.ngauge_substeps<<" "<<inputSubsteps;
      
      for(const std::vector<int>* counts : {&settings.nested_steps,&inputNested})
        {
          out<<" "<<counts->size();
          for(const int count : *counts)
            out<<" "<<count;
        }
      
      out<<" violation "<<forces.samples<<" "<<forces.violation.size();
      for(size_t l=0;l<forces.violation.size();l++)
        out<<" "<<forces.violation[l]<<" "<<forces.cost[l];
      
      return out.str();
    }
    
    /// Restore the state written by state, only if the input counts it was tuned from are unchanged
    ///
    /// Records of earlier versions carry no nested counts nor gauge substeps, which are then taken
    /// from the input; the oldest carry no input count, and are never restored
    template <typename EvolutionSettings>
    bool restore(EvolutionSettings& settings,
                 const std::string& data)
    {
      std::istringstream in(data);
      int storedSteps=0,storedSamples=0,storedInputSteps=0;
      double storedSum=0;
      in>>storedSteps>>storedSamples>>storedSum;
      
      bool restored=false;
      if(in>>storedInputSteps and storedInputSteps==inputSteps)
        {
          int substeps=0,storedInputSubsteps=0;
          std::vector<int> nested,storedInputNested;
          if(in>>substeps>>storedInputSubsteps)
            {
              for(std::vector<int>* counts : {&nested,&storedInputNested})
                {
                  size_t n=0;
                  in>>n;
                  counts->resize(n);
                  for(int& count : *counts)
                    in>>count;
                }
              
              if(in and storedInputSubsteps==inputSubsteps and storedInputNested==inputNested and nested.size()==settings.nested_steps.size())
                {
                  settings.ngauge_substeps=substeps;
                  settings.nested_steps=nested;
                  restored=true;
                  
                  // Sums of earlier versions, made of force norms, are not marked and are discarded
                  std::string tag;
                  if(in>>tag and tag=="violation")
                    {
                      StepTuningForces storedForces;
                      size_t nLevels=0;
                      in>>storedForces.samples>>nLevels;
                      storedForces.violation.resize(nLevels);
                      storedForces.cost.resize(nLevels);
                      for(size_t l=0;l<nLevels;l++)
                        in>>storedForces.violation[l]>>storedForces.cost[l];
                      
                      if(in)
                        forces=storedForces;
                    }
                }
            }
          else
            restored=true;
          
          if(restored)
            {
              settings.nmd_steps=storedSteps;
              samples=storedSamples;
              probabilitySum=storedSum;
            }
        }
      
      return restored;
    }
    
    /// Describe the step counts of all levels and the gauge substeps
    template <typename EvolutionSettings>
    static std::string counts_str(const EvolutionSettings& settings)
    {
      std::ostringstream out;
      out<<"NSteps {"<<settings.nmd_steps;
      for(const int nested : settings.nested_steps)
        out<<", "<<nested;
      out<<"} NSubSteps "<<settings.ngauge_substeps;
      
      return out.str();
    }
    
    /// Total steps of each fermion level, outermost first, then of the gauge one
    ///
    /// Each step of a level integrates two half-steps of the next one
    template <typename EvolutionSettings>
    static std::vector<double> level_steps(const EvolutionSettings& settings)
    {
      const size_t nLevels=settings.nested_steps.size()+2;
      std::vector<double> steps(nLevels);
      steps[0]=settings.nmd_steps;
      for(size_t l=1;l<nLevels;l++)
        steps[l]=2*steps[l-1]*((l+1<nLevels)?settings.nested_steps[l-1]:settings.ngauge_substeps);
      
      return steps;
    }
    
    /// Step counts of the levels as given in the input: the outer count, the nested ones, the gauge substeps
    template <typename EvolutionSettings>
    static std::vector<int> level_counts(const EvolutionSettings& settings)
    {
      std::vector<int> counts{settings.nmd_steps};
      counts.insert(counts.end(),settings.nested_steps.begin(),settings.nested_steps.end());
      counts.push_back(settings.ngauge_substeps);
      
      return counts;
    }
    
    /// Total steps of each level from the counts
    static std::vector<double> total_steps(const std::vector<int>& counts)
    {
      std::vector<double> steps(counts.size());
      steps[0]=counts[0];
      for(size_t l=1;l<counts.size();l++)
        steps[l]=2*steps[l-1]*counts[l];
      
      return steps;
    }
    
    /// Set the step counts of all levels and the gauge substeps from the energy violations of the block
    ///
    /// A level of coefficient K, integrated in N total steps, contributes K/N^4 to the mean squared energy
    /// violation, at a cost c*N. The target is the estimated violation of the current counts, rescaled by
    /// the step factor requested by the acceptance. The cheapest continuous solution has N proportional to
    /// (K/c)^(1/5), limited within levelMaxFactor of the current one; each count is then rounded down or up,
    /// and the cheapest combination reaching the target is taken, or the most accurate one if none does. The
    /// current counts are kept if they are within 30% of the target violation and 5% of the cost of the choice
    template <typename EvolutionSettings>
    void balance_levels(EvolutionSettings& settings,
                        const int trajectory,
                        const double stepFactor,
                        const int order)
    {
      const size_t nLevels=settings.nested_steps.size()+2;
      if(forces.samples>0 and forces.violation.size()==nLevels)
        {
          std::vector<double> K(nLevels),c(nLevels),weight(nLevels,0);
          for(size_t l=0;l<nLevels;l++)
            {
              // Times, and so costs, differ among ranks: the master's are taken, so that every rank
              // takes the same decision
              K[l]=broadcast(forces.violation[l]/forces.samples);
              c[l]=broadcast(forces.cost[l]/forces.samples);
              if(K[l]>0 and c[l]>0)
                weight[l]=std::pow(K[l]/c[l],0.2);
            }
          
          const auto error_of=
            [&](const std::vector<double>& steps)
            {
              double error=0;
              for(size_t l=0;l<nLevels;l++)
                error+=K[l]/std::pow(steps[l],4);
              
              return error;
            };
          
          const auto cost_of=
            [&](const std::vector<double>& steps)
            {
              double cost=0;
              for(size_t l=0;l<nLevels;l++)
                cost+=c[l]*steps[l];
              
              return cost;
            };
          
          const std::vector<int> current=
            level_counts(settings);
          const std::vector<double> currentSteps=
            total_steps(current);
          const double currentError=
            error_of(currentSteps);
          const double target=
            currentError*std::pow(stepFactor,-2.0*order);
          
          // Scale of the continuous optimum reaching the target
          double sum=0;
          for(size_t l=0;l<nLevels;l++)
            if(weight[l]>0)
              sum+=K[l]/std::pow(weight[l],4);
          
          std::vector<int> best=current;
          if(target>0 and sum>0)
            {
              const double scale=
                std::pow(sum/target,0.25);
              
              double bestError=0,bestCost=0;
              bool found=false,reaching=false;
              for(int mask=0;mask<(1<<nLevels);mask++)
                {
                  // Bit l of the mask rounds the count of level l up
                  std::vector<int> counts(nLevels);
                  double parent=0.5;
                  for(size_t l=0;l<nLevels;l++)
                    {
                      const double total=
                        std::clamp(scale*weight[l],currentSteps[l]/levelMaxFactor,currentSteps[l]*levelMaxFactor);
                      const double wanted=
                        total/(2*parent);
                      const double rounded=
                        ((mask>>l)&1)?std::ceil(wanted):std::floor(wanted);
                      counts[l]=std::max(1,static_cast<int>(std::min(rounded,1e6)));
                      parent*=2*counts[l];
                    }
                  
                  const std::vector<double> steps=
                    total_steps(counts);
                  const double error=
                    error_of(steps);
                  const double cost=
                    cost_of(steps);
                  const bool reaches=
                    (error<=target);
                  
                  // Prefer reaching the target at the lowest cost, otherwise the lowest error
                  const bool better=
                    (not found) or
                    (reaches and ((not reaching) or cost<bestCost)) or
                    ((not reaches) and (not reaching) and error<bestError);
                  if(better)
                    {
                      best=counts;
                      bestError=error;
                      bestCost=cost;
                      reaching=reaches;
                      found=true;
                    }
                }
              
              const bool keep=
                currentError<=1.3*target and currentError>=target/1.3 and cost_of(currentSteps)<=1.05*bestCost;
              if(keep)
                best=current;
            }
          
          const std::string previous=
            counts_str(settings);
          
          settings.nmd_steps=best[0];
          for(size_t l=1;l+1<nLevels;l++)
            settings.nested_steps[l-1]=best[l];
          settings.ngauge_substeps=best[nLevels-1];
          
          const std::vector<double> nextSteps=
            total_steps(best);
          std::string rms;
          for(size_t l=0;l<nLevels;l++)
            rms+=combine("%s%.3g",(l==0)?"":", ",std::sqrt(K[l])/(currentSteps[l]*currentSteps[l]));
          
          const std::string message=
            combine("Level balance after trajectory %d on %.3g measured trajectories: rms energy violation per level {%s}, %s -> %s, estimated rms deltaH %.3g -> %.3g, force seconds per trajectory %.4g -> %.4g\n",
                    trajectory,forces.samples,rms.c_str(),previous.c_str(),counts_str(settings).c_str(),
                    std::sqrt(currentError),std::sqrt(error_of(nextSteps)),cost_of(currentSteps),cost_of(nextSteps));
          MASTER_PRINTF("%s",message.c_str());
          FILE* report=open_file(reportPath,"a");
          master_fprintf(report,"%s",message.c_str());
          close_file(report);
        }
    }
    
    /// Update the step count using the integration scheme selected in the evolution settings
    ///
    /// With level balancing, the energy violations of the trajectory, if measured, are accumulated
    template <typename EvolutionSettings>
    void update(EvolutionSettings& settings,
                const int trajectory,
                const double deltaH,
                const ForceDiagnostics* diagnostics=nullptr,
                const std::vector<FermionFactor>& factors={})
    {
      int& steps=settings.nmd_steps;
      const int order=settings.hessian_free?4:2;
      
      if(until>0 and trajectory>after and trajectory<=until)
        {
          if(levels and diagnostics)
            forces.add(*diagnostics,factors,level_steps(settings));
          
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
              
              // With enough measured violations all levels are rebalanced together, otherwise only the outer one
              // is rescaled
              const bool balance=
                levels and forces.samples>=minForcesSamples;
              std::string message;
              if(balance)
                message=combine("Step tuning after trajectory %d: mean acceptance %.6f, target %.6f, step factor %.6f\n",
                                trajectory,acceptance,target,factor);
              else
                {
                  const int previous=steps;
                  const double next=std::clamp(std::round(steps*factor),1.0,
                                              double(std::numeric_limits<int>::max()));
                  steps=static_cast<int>(next);
                  message=combine("Step tuning after trajectory %d: mean acceptance %.6f, target %.6f, NSteps %d -> %d\n",
                                  trajectory,acceptance,target,previous,steps);
                  if(levels)
                    message+=combine("Level balance after trajectory %d postponed: %.3g measured trajectories, %g needed\n",
                                     trajectory,forces.samples,minForcesSamples);
                }
              
              MASTER_PRINTF("%s",message.c_str());
              FILE* report=open_file(reportPath,"a");
              master_fprintf(report,"%s",message.c_str());
              close_file(report);
              samples=0;
              probabilitySum=0;
              
              // The violations are kept, with less weight, after a rebalance, and fully until it happens
              if(balance)
                {
                  balance_levels(settings,trajectory,factor,order);
                  forces.decay(forcesMemory);
                }
            }
          
          if(trajectory==until)
            {
              samples=0;
              probabilitySum=0;
              forces.reset(settings.nested_steps.size()+2);
              const std::string message=
                levels?
                combine("Step tuning finished at trajectory %d: %s\n",trajectory,counts_str(settings).c_str()):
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
