#ifndef _FORCE_DIAGNOSTICS_HPP
#define _FORCE_DIAGNOSTICS_HPP

#include <algorithm>
#include <cmath>

#include "base/debug.hpp"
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
