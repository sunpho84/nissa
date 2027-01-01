#ifndef _TMCLOV_TUNING_HPP
#define _TMCLOV_TUNING_HPP

#include <array>
#include <cstdint>
#include <sstream>
#include <string>
#include <vector>

#include "base/field.hpp"
#include "base/random.hpp"
#include "hmc/theory_pars.hpp"
#include "measures/fermions/fermionic_meas.hpp"

namespace nissa
{
  /// Correlators measured for the tuning of a twisted-clover flavour, named in the physical basis,
  /// sink operator first, source always P5
  ///
  /// P5P5, V0P5 and A0P5 are charged correlators of two quarks of opposite r, S0P5, P5P5same and
  /// A0P5same of two quarks of the same r: S0P5 would vanish for opposite r, and P5P5same gives
  /// the pion of the same r to which S0P5 is normalized. The charged A0P5, being the twisted V0P5,
  /// renormalizes with Z_V, the A0P5same with Z_A. P5V0P5 is the charged pion with the local
  /// vector current, flavour diagonal and so equal in the two bases, inserted on one line at
  /// tmclovTuningInsertionTime(T) from the source, giving Z_V from the conservation of the charge
  enum TmclovTuningCorr{TUNING_P5P5,TUNING_V0P5,TUNING_S0P5,TUNING_P5P5_SAME,TUNING_A0P5,TUNING_A0P5_SAME,TUNING_P5V0P5};
  
  /// Number of correlators measured for the tuning
  constexpr int nTmclovTuningCorrs=7;
  
  /// Whether each correlator is of two quarks of the same r, its derivative being taken on one line and doubled
  inline constexpr bool tmclovTuningSameR[nTmclovTuningCorrs]=
    {false,false,true,true,false,true,false};
  
  /// Whether the derivatives of each correlator are measured, those of P5V0P5 needing more solves
  inline constexpr bool tmclovTuningHasDerivs[nTmclovTuningCorrs]=
    {true,true,true,true,true,true,false};
  
  /// Distance of the insertion of P5V0P5 from the source
  inline constexpr int tmclovTuningInsertionTime(const int T)
  {
    return T/4;
  }
  
  /// Value of a correlator, followed by its derivatives with respect to kappa, mass and cSW
  enum TmclovTuningDeriv{TUNING_VALUE,TUNING_D_KAPPA,TUNING_D_MASS,TUNING_D_CSW};
  
  /// Number of entries per correlator, the value and the three derivatives
  constexpr int nTmclovTuningDerivs=4;
  
  /// Names of the correlators, as written in the data file
  inline const char* tmclovTuningCorrName[nTmclovTuningCorrs]=
    {"P5P5","V0P5","S0P5","P5P5same","A0P5","A0P5same","P5V0P5"};
  
  /// Correlators of one gauge configuration and their valence derivatives
  ///
  /// P5P5 and V0P5 are real and A0P5 imaginary, exactly on each gauge configuration and noise,
  /// while S0P5 and A0P5same are imaginary and P5P5same and P5V0P5 real on the gauge average:
  /// only that component is kept. The derivatives of the charged correlators are exact, those of
  /// the correlators of the same r are twice the derivative of one of the two lines, which equals
  /// the derivative of the pair on the gauge average. The derivatives of P5V0P5 are not
  /// measured, and are not a number
  struct TmclovTuningCorrelators
  {
    /// Entries indexed as [correlator][derivative][t], with t measured from the source
    std::array<std::array<std::vector<double>,nTmclovTuningDerivs>,nTmclovTuningCorrs> data;
    
    /// Largest discarded component of P5P5, V0P5 and A0P5, relative to the largest kept one
    double discarded{0};
    
    /// Derivative of the fermion action of the flavour with respect to kappa, mass and cSW,
    /// estimated on the gauge configuration to add the dependence of the sea
    std::array<double,3> sea{};
    
    /// Number of noises of the estimate of sea, zero if not measured
    int nSeaHits{0};
    
    /// Real part of the trace of the propagator at the twisted mass, summed over each time slice,
    /// indexed as [noise][t], one per volume noise of the estimate of sea
    ///
    /// The disconnected part of the neutral pion, the twisted-basis scalar of the two flavours, whose
    /// traces are complex conjugate, needs products of different noises, so that each is kept
    std::vector<std::vector<double>> loops;
    
    /// Allocate for the given time extent, with all entries zero
    explicit TmclovTuningCorrelators(const int T)
    {
      for(auto& corr : data)
	for(auto& entry : corr)
	  entry.assign(T,0.0);
    }
  };
  
  /// Parameters of a twisted-clover valence quark
  struct TmclovTuningQuark
  {
    /// Hopping parameter
    double kappa;
    
    /// Twisted mass
    double mass;
    
    /// Clover coefficient
    double cSW;
  };
  
  /// Apply the derivative of the Dirac operator with respect to one parameter
  ///
  /// D=1/(2*kappa)+Cl-H/2+i*mass*gamma5, with Cl linear in cSW, so that the insertion for cSW is
  /// the clover term at unit cSW
  void apply_tmclov_tuning_insertion(LxField<spincolor>& out,
				     const TmclovTuningDeriv deriv,
				     const double kappa,
				     const LxField<clover_term_t>& unitClover,
				     const LxField<spincolor>& in);
  
  /// Estimate eta^dagger*D^-1*dD/dlambda*eta for kappa, mass and cSW
  ///
  /// The default solves D^dagger=gamma5*D(-mass)*gamma5 once on eta, serving the three
  /// insertions; direct solves D on each inserted noise instead, to check the former. With
  /// mixedPrecision the solves iterate in single precision, with reliable updates in double.
  /// If loop is given, the real part of the trace of D^-1 on each time slice, estimated with the
  /// same solve, is written into it, which the direct solves do not allow
  std::array<complex,3> tmclov_tuning_traces(const LxField<quad_su3>& conf,
					     const TmclovTuningQuark& quark,
					     const double residue,
					     const LxField<spincolor>& eta,
					     const bool direct=false,
					     const bool mixedPrecision=false,
					     std::vector<double>* loop=nullptr);
  
  /// Measure the correlators and their derivatives on a configuration including the boundary phases
  ///
  /// The source of each hit is a noise, dense in spin and colour, on a time slice drawn, with the
  /// noise, from a stream seeded with seed and independent of the global generator, the vector
  /// current of P5V0P5 being inserted tmclovTuningInsertionTime(T) after it. The
  /// derivatives are taken with respect to the parameters of quark; spectator gives the second
  /// line of the correlators of the same r, and coincides with quark except to check the
  /// derivative of one line. With nSeaHits volume noises, the derivative of the fermion action
  /// of deg flavours is estimated too, to add the dependence of the sea, and from the same solves
  /// the trace of the propagator on each time slice, for the disconnected part of the neutral pion
  TmclovTuningCorrelators compute_tmclov_tuning_correlators(const LxField<quad_su3>& conf,
							     const TmclovTuningQuark& quark,
							     const TmclovTuningQuark& spectator,
							     const double residue,
							     const int nhits,
							     const int nSeaHits,
							     const int deg,
							     const rnd_t noise,
							     const uint32_t seed,
							     const bool mixedPrecision=false);
  
  /// Parameters of the measurements for the tuning of kappa, twisted mass and cSW
  struct TmclovTuningMeasPars :
    base_fermionic_meas_t
  {
    /// Number of gauge configurations measured, starting from After
    int nConfs;
    
    /// Flavour of the theory whose parameters are tuned
    int flavour;
    
    /// Seed of the noise stream, combined with the trajectory number
    int seed;
    
    /// Number of volume noises estimating the derivative of the fermion action, for the dependence of
    /// the sea, and the traces of the propagator for the neutral pion, which need at least two
    int nSeaHits;
    
    /// Whether the solves iterate in single precision, with reliable updates reaching the residue in double
    ///
    /// To be moved in the future into base_fermionic_meas_t, with a common parser rule, so that every
    /// fermionic measurement has it, passing it to inv_stD_cg for the staggered ones
    int mixedPrecision;
    
    /// Default number of gauge configurations, enough for the jackknife error to be reliable
    int def_nConfs() const
    {
      return 30;
    }
    
    /// Default flavour
    int def_flavour() const
    {
      return 0;
    }
    
    /// Default seed
    int def_seed() const
    {
      return 7357;
    }
    
    /// Default number of volume noises for the sea
    int def_nSeaHits() const
    {
      return 4;
    }
    
    /// Default precision: mixed, the residue being reached in double anyway
    int def_mixedPrecision() const
    {
      return 1;
    }
    
    /// Default first trajectory
    int def_tuning_after() const
    {
      return 100;
    }
    
    /// Default noise
    rnd_t def_tuning_rnd_type() const
    {
      return RND_Z4;
    }
    
    /// Default path of the data
    std::string def_path() const
    {
      return "tmclov_tuning";
    }
    
    /// Whether the measurement is due: every Each trajectories from After, NConfs times
    int measure_is_due(const int extItheory,
		       const int iconf) const
    {
      return
	itheory==extItheory and
	each>0 and
	iconf>=after and
	(iconf-after)%each==0 and
	(iconf-after)/each<nConfs;
    }
    
    /// Print the parameters
    int master_fprintf(FILE *fout,
		       const bool& full=false) const
    {
      return nissa::master_fprintf(fout,"%s",get_str(full).c_str());
    }
    
    /// Parameters in input syntax
    std::string get_str(const bool full=false) const
    {
      std::ostringstream os;
      
      os<<"MeasTmclovTuning\n";
      if(each!=def_each() or full) os<<" Each\t\t=\t"<<each<<"\n";
      if(after!=def_tuning_after() or full) os<<" After\t\t=\t"<<after<<"\n";
      if(path!=def_path() or full) os<<" Path\t\t=\t\""<<path<<"\"\n";
      if(residue!=def_residue() or full) os<<" Residue\t=\t"<<residue<<"\n";
      if(itheory!=def_itheory() or full) os<<" ITheory\t=\t"<<itheory<<"\n";
      if(rnd_type!=def_tuning_rnd_type() or full) os<<" NoiseType\t=\t"<<rnd_t_str[rnd_type]<<"\n";
      if(nhits!=def_nhits() or full) os<<" NHits\t\t=\t"<<nhits<<"\n";
      if(nConfs!=def_nConfs() or full) os<<" NConfs\t\t=\t"<<nConfs<<"\n";
      if(flavour!=def_flavour() or full) os<<" Flavour\t=\t"<<flavour<<"\n";
      if(seed!=def_seed() or full) os<<" Seed\t\t=\t"<<seed<<"\n";
      if(nSeaHits!=def_nSeaHits() or full) os<<" NSeaHits\t=\t"<<nSeaHits<<"\n";
      if(mixedPrecision!=def_mixedPrecision() or full) os<<" MixedPrecision\t=\t"<<mixedPrecision<<"\n";
      
      return os.str();
    }
    
    /// Whether any parameter differs from its default
    bool is_nonstandard() const
    {
      return
	each!=def_each() or
	after!=def_tuning_after() or
	path!=def_path() or
	residue!=def_residue() or
	itheory!=def_itheory() or
	rnd_type!=def_tuning_rnd_type() or
	nhits!=def_nhits() or
	nConfs!=def_nConfs() or
	flavour!=def_flavour() or
	seed!=def_seed() or
	nSeaHits!=def_nSeaHits() or
	mixedPrecision!=def_mixedPrecision();
    }
    
    /// Construct with the defaults
    TmclovTuningMeasPars() :
      nConfs(def_nConfs()),
      flavour(def_flavour()),
      seed(def_seed()),
      nSeaHits(def_nSeaHits()),
      mixedPrecision(def_mixedPrecision())
    {
      path=def_path();
      after=def_tuning_after();
      rnd_type=def_tuning_rnd_type();
    }
    
    /// Destructor, virtual as the base has virtual methods
    virtual ~TmclovTuningMeasPars()
    {
    }
  };
  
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
  ///
  /// The data are analysed by projects/generate_confs/tmclov_tuning_plot.py
  void write_tmclov_tuning_record(FILE* file,
				  const TmclovTuningRecord& record,
				  const int nhits);
  
  /// Measure the tuning correlators on the smeared gauge configuration and append them to the data file
  void measure_tmclov_tuning(const EoField<quad_su3>& conf,
			     const theory_pars_t& tp,
			     const TmclovTuningMeasPars& pars,
			     const int iconf,
			     const int confCreated);
}

#endif
