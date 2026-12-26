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

namespace nissa
{
  /// Force norms and costs of the levels, summed over the measured trajectories of a tuning block
  struct StepTuningForces
  {
    /// Number of measured trajectories summed
    int samples{0};
    
    /// Squared norm of the projected force of each factor
    std::vector<double> factorNorm2;
    
    /// Seconds per evaluation of each factor, from the solves to the unprojected force
    std::vector<double> factorCost;
    
    /// Seconds per call of a fermion level spent outside the factors, in smearing and remapping
    double overhead{0};
    
    /// Squared norm of the gauge force
    double gaugeNorm2{0};
    
    /// Seconds per evaluation of the gauge force
    double gaugeCost{0};
    
    /// Clear the sums, sized for the given number of factors
    void reset(const size_t nFactors)
    {
      samples=0;
      factorNorm2.assign(nFactors,0);
      factorCost.assign(nFactors,0);
      overhead=0;
      gaugeNorm2=0;
      gaugeCost=0;
    }
    
    /// Add the diagnostics of one trajectory
    void add(const ForceDiagnostics& diagnostics,
             const std::vector<FermionFactor>& factors)
    {
      if(factorNorm2.size()!=factors.size())
        reset(factors.size());
      
      if(diagnostics.gauge.samples>0 and diagnostics.fermion.samples>0 and diagnostics.factors.size()==factors.size())
        {
          // Each call of a level evaluates all its factors, so the calls are counted once per level
          std::vector<int> levelCalls;
          double factorSeconds=0;
          for(size_t i=0;i<factors.size();i++)
            {
              const FactorForceStatistics& factor=
                diagnostics.factors[i];
              
              if(factor.evaluations>0)
                {
                  factorNorm2[i]+=factor.force.mean;
                  factorCost[i]+=factor.seconds/factor.evaluations;
                  factorSeconds+=factor.seconds;
                  
                  const size_t level=
                    factors[i].level;
                  if(levelCalls.size()<=level)
                    levelCalls.resize(level+1,0);
                  levelCalls[level]=std::max(levelCalls[level],factor.evaluations);
                }
            }
          
          int calls=0;
          for(const int levelCall : levelCalls)
            calls+=levelCall;
          
          if(calls>0)
            overhead+=std::max(0.0,diagnostics.fermion.forceTime-factorSeconds)/calls;
          gaugeNorm2+=diagnostics.gauge.mean;
          gaugeCost+=diagnostics.gauge.forceTime/diagnostics.gauge.samples;
          samples++;
        }
    }
    
    /// Cost model of a grouping of the factors into levels, plus the gauge
    ///
    /// A level of force norm F and cost c per evaluation, integrated in N steps, contributes an energy
    /// error proportional to (F/N)^2: at fixed total error the cheapest choice has N proportional to
    /// (F^2/c)^(1/3), with a cost proportional to S^(3/2), S being the sum of (c^2*F^2)^(1/3)
    double cost_sum(const std::vector<int>& group) const
    {
      int nGroups=0;
      for(const int g : group)
        nGroups=std::max(nGroups,g+1);
      
      std::vector<double> norm2(nGroups,0),cost(nGroups,overhead);
      for(size_t i=0;i<group.size();i++)
        {
          norm2[group[i]]+=factorNorm2[i];
          cost[group[i]]+=factorCost[i];
        }
      
      double sum=std::cbrt(gaugeCost*gaugeCost*gaugeNorm2);
      for(int g=0;g<nGroups;g++)
        sum+=std::cbrt(cost[g]*cost[g]*norm2[g]);
      
      return sum;
    }
    
    /// Weight (F^2/c)^(1/3) to which the optimal number of steps of a group is proportional
    double weight(const std::vector<int>& group,
                  const int g) const
    {
      double norm2=0,cost=overhead;
      for(size_t i=0;i<group.size();i++)
        if(group[i]==g)
          {
            norm2+=factorNorm2[i];
            cost+=factorCost[i];
          }
      
      return (cost>0)?std::cbrt(norm2/cost):0;
    }
    
    /// Weight of the gauge level
    double gauge_weight() const
    {
      return (gaugeCost>0)?std::cbrt(gaugeNorm2/gaugeCost):0;
    }
    
    /// Describe the grouping of lowest estimated cost, among all the partitions of up to ten factors
    std::string suggest_timescales(const std::vector<FermionFactor>& factors) const
    {
      const size_t n=factors.size();
      std::vector<int> current(n);
      for(size_t i=0;i<n;i++)
        current[i]=factors[i].level;
      
      std::ostringstream out;
      if(n>0 and n<=10)
        {
          // Enumerate the partitions as restricted growth strings
          std::vector<int> group(n,0),best=current;
          double bestSum=cost_sum(current);
          const double currentSum=bestSum;
          bool more=true;
          while(more)
            {
              const double sum=
                cost_sum(group);
              if(sum<bestSum)
                {
                  bestSum=sum;
                  best=group;
                }
              
              // Next string: increase the last digit that can grow, resetting the following ones
              int i=n-1;
              bool found=false;
              while(i>0 and not found)
                {
                  const int maxPrevious=
                    *std::max_element(group.begin(),group.begin()+i);
                  if(group[i]<=maxPrevious)
                    found=true;
                  else
                    i--;
                }
              
              if(found)
                {
                  group[i]++;
                  std::fill(group.begin()+i+1,group.end(),0);
                }
              else
                more=false;
            }
          
          // Levels ordered by increasing number of steps, the outermost first
          int nGroups=0;
          for(const int g : best)
            nGroups=std::max(nGroups,g+1);
          std::vector<int> order(nGroups);
          for(int g=0;g<nGroups;g++)
            order[g]=g;
          std::sort(order.begin(),order.end(),[&](const int a,const int b){return weight(best,a)<weight(best,b);});
          std::vector<int> levelOfGroup(nGroups);
          for(int l=0;l<nGroups;l++)
            levelOfGroup[order[l]]=l;
          
          int nFlavours=0;
          for(const FermionFactor& factor : factors)
            nFlavours=std::max(nFlavours,factor.flavour+1);
          
          out<<"suggested Timescales";
          for(int flavour=0;flavour<nFlavours;flavour++)
            {
              out<<" flavour "<<flavour<<" {";
              bool first=true;
              for(size_t i=0;i<n;i++)
                if(factors[i].flavour==flavour)
                  {
                    out<<(first?"":", ")<<levelOfGroup[best[i]];
                    first=false;
                  }
              out<<"}";
            }
          out<<", estimated cost "<<std::setprecision(3)<<std::pow(bestSum/currentSum,1.5)<<" of the current at equal energy error";
        }
      
      return out.str();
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
    
    /// Whether the nested step counts and the gauge substeps are balanced on the force diagnostics
    bool levels{false};
    
    /// Nested step counts given in the input
    std::vector<int> inputNested;
    
    /// Gauge substeps given in the input
    int inputSubsteps{0};
    
    /// Force diagnostics of the current block, used when balancing the levels
    StepTuningForces forces;
    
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
    
    /// Restart state: effective counts, partial block, input counts they were tuned from, force sums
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
      
      out<<" "<<forces.samples<<" "<<forces.factorNorm2.size()<<" "<<forces.overhead<<" "<<forces.gaugeNorm2<<" "<<forces.gaugeCost;
      for(size_t i=0;i<forces.factorNorm2.size();i++)
        out<<" "<<forces.factorNorm2[i]<<" "<<forces.factorCost[i];
      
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
                  
                  StepTuningForces storedForces;
                  size_t nFactors=0;
                  in>>storedForces.samples>>nFactors>>storedForces.overhead>>storedForces.gaugeNorm2>>storedForces.gaugeCost;
                  storedForces.factorNorm2.resize(nFactors);
                  storedForces.factorCost.resize(nFactors);
                  for(size_t i=0;i<nFactors;i++)
                    in>>storedForces.factorNorm2[i]>>storedForces.factorCost[i];
                  
                  if(in)
                    forces=storedForces;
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
    
    /// Round a count to the target, keeping it unless the target is farther than 0.6, to avoid flipping between integers
    static int balanced_count(const int current,
                              const double target)
    {
      return (std::abs(target-current)>0.6)?std::max(1,static_cast<int>(std::lround(target))):current;
    }
    
    /// Set the step counts of all levels and the gauge substeps from the force diagnostics of the block
    ///
    /// The total steps N of each level are made proportional to (F^2/c)^(1/3), with the scale which
    /// gives the estimated energy error sum(F^2/N^2) of the current counts all multiplied by
    /// stepFactor, the change requested by the acceptance; each step of a level integrates two
    /// half-steps of the next one
    template <typename EvolutionSettings>
    void balance_levels(EvolutionSettings& settings,
                        const std::vector<FermionFactor>& factors,
                        const int trajectory,
                        const double stepFactor)
    {
      if(forces.samples>0)
        {
          std::vector<int> group(factors.size());
          for(size_t i=0;i<factors.size();i++)
            group[i]=factors[i].level;
          
          // Force norms, weights and current total steps of the fermion levels, then of the gauge
          const size_t nLevels=settings.nested_steps.size()+2;
          std::vector<double> norm2(nLevels,0),weight(nLevels),steps(nLevels);
          for(size_t i=0;i<factors.size();i++)
            norm2[group[i]]+=forces.factorNorm2[i];
          norm2[nLevels-1]=forces.gaugeNorm2;
          
          steps[0]=settings.nmd_steps;
          for(size_t l=1;l<nLevels;l++)
            steps[l]=2*steps[l-1]*((l<nLevels-1)?settings.nested_steps[l-1]:settings.ngauge_substeps);
          
          double error=0,optimalError=0;
          for(size_t l=0;l<nLevels;l++)
            {
              weight[l]=(l<nLevels-1)?forces.weight(group,l):forces.gauge_weight();
              error+=norm2[l]/(steps[l]*steps[l]);
              if(weight[l]>0)
                optimalError+=norm2[l]/(weight[l]*weight[l]);
            }
          
          const std::string previous=
            counts_str(settings);
          
          if(error>0 and optimalError>0)
            {
              // Steps lambda*weight give the current error, rescaled by the acceptance
              const double lambda=
                stepFactor*std::sqrt(optimalError/error);
              
              settings.nmd_steps=balanced_count(settings.nmd_steps,lambda*weight[0]);
              double parentSteps=settings.nmd_steps;
              for(size_t l=1;l<nLevels;l++)
                {
                  int& count=
                    (l<nLevels-1)?settings.nested_steps[l-1]:settings.ngauge_substeps;
                  count=balanced_count(count,lambda*weight[l]/(2*parentSteps));
                  parentSteps*=2*count;
                }
            }
          
          const std::string message=
            combine("Level balance after trajectory %d on %d measured trajectories: %s -> %s, %s\n",
                    trajectory,forces.samples,previous.c_str(),counts_str(settings).c_str(),
                    forces.suggest_timescales(factors).c_str());
          MASTER_PRINTF("%s",message.c_str());
          FILE* report=open_file(reportPath,"a");
          master_fprintf(report,"%s",message.c_str());
          close_file(report);
        }
    }
    
    /// Update the step count using the integration scheme selected in the evolution settings
    ///
    /// With level balancing, the force diagnostics of the trajectory, if measured, are accumulated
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
            forces.add(*diagnostics,factors);
          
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
              
              // With measured forces all levels are rescaled together, otherwise only the outer one
              const bool balance=
                levels and forces.samples>0;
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
                }
              
              MASTER_PRINTF("%s",message.c_str());
              FILE* report=open_file(reportPath,"a");
              master_fprintf(report,"%s",message.c_str());
              close_file(report);
              samples=0;
              probabilitySum=0;
              
              if(balance)
                balance_levels(settings,factors,trajectory,factor);
              forces.reset(factors.size());
            }
          
          if(trajectory==until)
            {
              samples=0;
              probabilitySum=0;
              forces.reset(factors.size());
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
