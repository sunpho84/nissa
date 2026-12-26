#ifndef _TMCLOV_TUNING_ANALYSIS_HPP
#define _TMCLOV_TUNING_ANALYSIS_HPP

#include <array>
#include <cstdio>
#include <string>
#include <vector>

#include "hmc/tune/tmclov_tuning.hpp"

namespace nissa
{
  /// Correlators of one gauge configuration, with the parameters they were measured at
  struct TmclovTuningRecord
  {
    /// Trajectory of the gauge configuration
    int iconf;
    
    /// Hopping parameter
    double kappa;
    
    /// Twisted mass
    double mass;
    
    /// Clover coefficient
    double cSW;
    
    /// Correlators and derivatives
    TmclovTuningCorrelators corr;
  };
  
  /// Append the correlators of a gauge configuration to an open data file, from the master rank
  void write_tmclov_tuning_record(FILE* file,
				  const TmclovTuningRecord& record,
				  const int nhits);
  
  /// Read all the records of a data file, the last one for each repeated trajectory
  std::vector<TmclovTuningRecord> read_tmclov_tuning_data(const std::string& path);
  
  /// Estimators reported at each time, from the averaged correlators
  enum TmclovTuningEstimator{ESTIMATOR_M_PCAC,
    ESTIMATOR_M_EFF,
    ESTIMATOR_M_EFF_SAME,
    ESTIMATOR_M_EFF_S0P5,
    ESTIMATOR_F_PI,
    ESTIMATOR_M_OVER_F,
    ESTIMATOR_S0P5_RATIO,
    ESTIMATOR_OS_TM_SPLITTING};
  
  /// Number of estimators
  constexpr int nTmclovTuningEstimators=8;
  
  /// Names of the estimators, as written in the report
  inline const char* tmclovTuningEstimatorName[nTmclovTuningEstimators]=
    {"m_PCAC","aM_eff(P5P5)","aM_eff(P5P5same)","aM_eff(S0P5)","af_pi","M_pi/f_pi","S0P5/P5P5same","a^2(M_OS^2-M_TM^2)"};
  
  /// Estimators at each time from 1 to T/2-1, with their derivatives with respect to kappa, mass and cSW
  ///
  /// Effective masses solve the cosh ratio of t and t+1, being not a number where it does not
  /// exceed one. f_pi=2*mass*G/M^2 at maximal twist, with M the effective mass and
  /// G^2=2*M*P5P5(t)/[exp(-M*t)+exp(-M*(T-t))]
  struct TmclovTuningEstimators
  {
    /// Values, indexed as [estimator][t]
    std::array<std::vector<double>,nTmclovTuningEstimators> value;
    
    /// Derivatives, indexed as [estimator][t][parameter]
    std::array<std::vector<std::array<double,3>>,nTmclovTuningEstimators> derivative;
  };
  
  /// Compute the estimators from the average of the records with the given weights, folded in time
  ///
  /// The derivatives include the dependence of the sea if requested, as the covariance of each
  /// correlator with the derivative of the fermion action
  TmclovTuningEstimators compute_tmclov_tuning_estimators(const std::vector<TmclovTuningRecord>& records,
							   const std::vector<double>& weights,
							   const bool includeSea);
  
  /// Analyse the records and write the report of the estimators at each time
  ///
  /// Each estimator is given with its valence derivatives and, if measured on all the gauge
  /// configurations, with the derivatives including the sea, all with errors from the jackknife
  /// over gauge configurations. Fits, windows and the choice of the new parameters are left to
  /// external tools reading the data file. Returns whether the analysis succeeded
  bool analyze_tmclov_tuning(FILE* report,
			     const std::vector<TmclovTuningRecord>& records);
}

#endif
