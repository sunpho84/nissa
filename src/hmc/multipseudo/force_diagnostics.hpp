#ifndef _FORCE_DIAGNOSTICS_HPP
#define _FORCE_DIAGNOSTICS_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#include "base/debug.hpp"
#include "hmc/multipseudo/fermion_factors.hpp"
#include "routines/ios.hpp"

namespace nissa
{
  /// Fluctuations of the global squared Frobenius norm at existing force evaluations
  struct ForceStatistics
  {
    /// Number of sampled evaluations
    int samples{0};
    
    /// Mean of the global squared force norm
    double mean{0};
    
    /// Sum of squared deviations accumulated with Welford's recurrence
    double m2{0};
    
    /// Largest sampled global squared norm
    double maximum{0};
    
    /// Most recently sampled squared norm
    double last{0};
    
    /// Cumulative force evaluation time, excluding diagnostic reductions
    double forceTime{0};
    
    /// Cumulative time spent measuring the force norms
    double diagnosticTime{0};
    
    /// Accumulate one complete projected force before multiplication by the MD step
    void add(const double norm2,
             const double seconds,
             const double diagnosticSeconds)
    {
      last=norm2;
      samples++;
      const double delta=norm2-mean;
      mean+=delta/samples;
      m2+=delta*(norm2-mean);
      maximum=std::max(maximum,norm2);
      forceTime+=seconds;
      diagnosticTime+=diagnosticSeconds;
    }
    
    /// Measure a projected force and separate its evaluation time from the norm reduction
    /// start is the timestamp taken immediately before force computation
    template <typename ForceField>
    void addComputingNorm(const ForceField& force,
                          const double start)
    {
      const double finish=take_time();
      const double norm2=force.norm2();
      add(norm2,finish-start,take_time()-finish);
    }
    
    /// Append labeled quantities, keeping extensive norms for future integrator estimates
    void report(FILE* file,
                const int trajectory,
                const int nsteps,
                const int substeps,
                const char* force,
                const double nlinks) const
    {
      if(samples>0)
        master_fprintf(file,
                       "Trajectory %d NSteps %d NSubSteps %d %s samples %d mean_norm2 %.16g variance_norm2 %.16g max_norm2 %.16g rms_per_link %.16g force_seconds %.6f diagnostic_seconds %.6f\n",
                       trajectory,nsteps,substeps,force,samples,mean,
                       samples>1?m2/(samples-1):0,maximum,std::sqrt(mean/nlinks),
                       forceTime,diagnosticTime);
    }
  };
  
  /// Force and solver cost of one determinant factor
  struct FactorForceStatistics
  {
    /// Projected force of the factor, sampled where the total fermion force is
    ForceStatistics force;
    
    /// Force evaluations, the two of a displaced force included
    int evaluations{0};
    
    /// Time spent in the evaluations, from the solves to the unprojected force
    double seconds{0};
    
    /// Solver iterations in double precision
    int64_t doubleIterations{0};
    
    /// Solver iterations in single precision
    int64_t singleIterations{0};
    
    /// Append the force moments and the cost, labelled by the description of the factor
    void report(FILE* file,
                const int trajectory,
                const int nsteps,
                const int substeps,
                const int index,
                const FermionFactor& factor,
                const double nlinks) const
    {
      if(evaluations>0)
        master_fprintf(file,
                       "Trajectory %d NSteps %d NSubSteps %d factor %d flavour %d level %d shift_num %.16g shift_den %.16g ratio %d samples %d mean_norm2 %.16g variance_norm2 %.16g max_norm2 %.16g rms_per_link %.16g evaluations %d force_seconds %.6f diagnostic_seconds %.6f double_iterations %lld single_iterations %lld\n",
                       trajectory,nsteps,substeps,index,factor.flavour,factor.level,
                       factor.shiftNum,factor.ratio?factor.shiftDen:0.0,factor.ratio,
                       force.samples,force.mean,force.samples>1?force.m2/(force.samples-1):0,
                       force.maximum,std::sqrt(force.mean/nlinks),evaluations,seconds,
                       force.diagnosticTime,(long long)doubleIterations,(long long)singleIterations);
    }
  };
  
  /// Diagnostics collected during one forward molecular dynamics trajectory
  struct ForceDiagnostics
  {
    /// Gauge force statistics at inner integrator kicks
    ForceStatistics gauge;
    
    /// Total fermion force statistics after smearing remapping at outer kicks
    ForceStatistics fermion;
    
    /// Gauge norms sampled at the same configurations as the fermion force
    ForceStatistics pairedGauge;
    
    /// Fermion norms sampled alongside the gauge norms
    ForceStatistics pairedFermion;
    
    /// Sum of paired deviations for covariance of the two squared norms
    double crossM2{0};
    
    /// Statistics of each determinant factor, indexed as fermion_factors lists them
    std::vector<FactorForceStatistics> factors;
    
    /// Kinetic energy given to the momenta by the kicks of each fermion level, filled by the Omelyan integrator
    std::vector<double> levelKickEnergy;
    
    /// Energy violation of each fermion level, then of the gauge one
    ///
    /// The violation of a fermion level is the change of the action of its factors plus the kinetic energy
    /// given by its kicks, the error of the integrator in following that part of the action; the gauge one
    /// is the rest of the total, so that they sum to the change of the Hamiltonian
    std::vector<double> levelEnergyViolation;
    
    /// Total time spent measuring the factors, to be kept out of the fermion force time
    double factorDiagnosticTime() const
    {
      double time=0;
      for(const FactorForceStatistics& factor : factors)
        time+=factor.force.diagnosticTime;
      
      return time;
    }
    
    /// Pair an outer force with the last gauge kick, which leaves the gauge field fixed
    void pair()
    {
      if(gauge.samples>0)
        {
          const double delta=gauge.last-pairedGauge.mean;
          pairedGauge.add(gauge.last,0,0);
          pairedFermion.add(fermion.last,0,0);
          crossM2+=delta*(fermion.last-pairedFermion.mean);
        }
    }
    
    /// Compute the energy violation of the levels from the factor actions at the start and end of the trajectory
    void setEnergyViolation(const std::vector<FermionFactor>& factorList,
                            const std::vector<double>& initialActions,
                            const std::vector<double>& finalActions,
                            const double deltaH)
    {
      const size_t nLevels=levelKickEnergy.size();
      levelEnergyViolation.assign(nLevels+1,0);
      double fermion=0;
      for(size_t l=0;l<nLevels;l++)
        levelEnergyViolation[l]=levelKickEnergy[l];
      
      for(size_t i=0;i<factorList.size();i++)
        levelEnergyViolation[factorList[i].level]+=finalActions[i]-initialActions[i];
      
      for(size_t l=0;l<nLevels;l++)
        fermion+=levelEnergyViolation[l];
      levelEnergyViolation[nLevels]=deltaH-fermion;
    }
    
    /// Describe the energy violation of the levels
    std::string energyViolationStr() const
    {
      std::string out;
      const size_t n=levelEnergyViolation.size();
      for(size_t l=0;l<n;l++)
        out+=(l+1<n)?combine("level %zu %.6g ",l,levelEnergyViolation[l]):combine("gauge %.6g",levelEnergyViolation[l]);
      
      return out;
    }
    
    /// Append the energy violation of the levels
    void reportEnergyViolation(FILE* file,
                               const int trajectory,
                               const int nsteps,
                               const int substeps) const
    {
      if(not levelEnergyViolation.empty())
        master_fprintf(file,"Trajectory %d NSteps %d NSubSteps %d energy violation %s\n",
                       trajectory,nsteps,substeps,energyViolationStr().c_str());
    }
    
    /// Append the statistics for matched configurations, used for covariance-aware tuning
    void reportPairs(FILE* file,
                     const int trajectory,
                     const int nsteps,
                     const int substeps) const
    {
      const int n=pairedGauge.samples;
      if(n>0)
        master_fprintf(file,
                       "Trajectory %d NSteps %d NSubSteps %d paired samples %d gauge_mean_norm2 %.16g fermion_mean_norm2 %.16g gauge_variance_norm2 %.16g fermion_variance_norm2 %.16g covariance_norm2 %.16g\n",
                       trajectory,nsteps,substeps,n,pairedGauge.mean,pairedFermion.mean,
                       n>1?pairedGauge.m2/(n-1):0,n>1?pairedFermion.m2/(n-1):0,
                       n>1?crossM2/(n-1):0);
    }
  };
}

#endif
