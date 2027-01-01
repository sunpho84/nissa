#ifndef _MULTIPSEUDO_RHMC_STEP_HPP
#define _MULTIPSEUDO_RHMC_STEP_HPP

#include <variant>

#include "base/random.hpp"
#include "step_tuning.hpp"
#include "base/debug.hpp"
#include "hmc/multipseudo/fermion_factors.hpp"
#include "hmc/theory_pars.hpp"
#include "linalgs/linalgs.hpp"
#include "new_types/rat_approx.hpp"
#include "geometry/geometry_eo.hpp"
#include "operations/gaugeconf.hpp"

namespace nissa
{
  //evolution parameters for hybrid monte carlo
  struct hmc_evol_pars_t
  {
    /// Fourth-order displaced-force integration, otherwise ordinary Omelyan
    bool hessian_free{def_hessian_free};
    
    /// Theory used for evolution
    int id_sea_theory{def_id_sea_theory};
    
    /// Total requested trajectories
    int ntraj_tot{def_ntraj_tot};
    
    /// Initial trajectories with unconditional acceptance
    int skip_mtest_ntraj{def_skip_mtest_ntraj};
    
    /// Molecular dynamics trajectory length
    double traj_length{def_traj_length};
    
    /// Squared relative residue for action inversions
    double pf_action_residue{def_pf_action_residue};
    
    /// Squared relative residue of the force inversions of each determinant factor, in flavour
    /// order and from the lightest; a single value applies to all factors
    std::vector<double> md_residues{def_md_residue};
    
    /// Residue of the force inversions of each determinant factor of the theory
    std::vector<double> forceResidues(const theory_pars_t& theory) const
    {
      const size_t nFactors=
	fermion_factors(theory).size();
      
      if(md_residues.size()!=1 and md_residues.size()!=nFactors)
	CRASH("MdResidue lists %zu residues, but there are %zu determinant factors",md_residues.size(),nFactors);
      
      for(const double residue : md_residues)
	if(not(residue>0))
	  CRASH("MdResidue must be positive, received %lg",residue);
      
      if(md_residues.size()==1)
	return std::vector<double>(nFactors,md_residues.front());
      
      return md_residues;
    }
    
    /// Number of past solutions from which the multigrid forecasts the guess of the force solves of
    /// each determinant factor, in flavour order and from the lightest, none if zero; a single
    /// value applies to all factors
    std::vector<int> chrono_max_dims{def_chrono_max_dim};
    
    /// Number of past solutions forecasting the force solves of each determinant factor of the theory
    std::vector<int> forceChronoMaxDims(const theory_pars_t& theory) const
    {
      const size_t nFactors=
	fermion_factors(theory).size();
      
      if(chrono_max_dims.size()!=1 and chrono_max_dims.size()!=nFactors)
	CRASH("ChronoMaxDim lists %zu values, but there are %zu determinant factors",chrono_max_dims.size(),nFactors);
      
      for(const int maxDim : chrono_max_dims)
	if(maxDim<0)
	  CRASH("ChronoMaxDim must not be negative, received %d",maxDim);
      
      if(chrono_max_dims.size()==1)
	return std::vector<int>(nFactors,chrono_max_dims.front());
      
      return chrono_max_dims;
    }
    
    /// Outer integration steps per trajectory
    int nmd_steps{def_nmd_steps};
    
    /// Gauge substeps per half-step of the innermost fermion level
    int ngauge_substeps{def_ngauge_substeps};
    
    /// Steps per half-step of the parent, for the fermion levels after the outermost one
    std::vector<int> nested_steps;
    
    /// Acceptance controller and partial block state
    StepTuning step_tuning{};
    
    /// Forward trajectory cadence for force fluctuation diagnostics, zero disables
    int diagnostics_force_each{def_diagnostics_force_each};
    
    /// Append-only force diagnostic report
    std::string diagnostics_force_path{def_diagnostics_force_path};
    
    /// Interval between reversibility checkpoints, with zero disabling the diagnostic
    int check_reversibility_each{def_check_reversibility_each};
    
    /// Path of the pending forward trajectory data
    std::string reversibility_check_data_path{def_reversibility_check_data_path};
    
    /// Path of the append-only reversibility report
    std::string reversibility_report_path{def_reversibility_report_path};
    
    /// Archive completed reversibility checkpoints with the trajectory number
    bool preserve_reversibility_check{def_preserve_reversibility_check};
    
    /// Solve the force systems in single precision with double-precision verification and correction; the input
    /// accepts MixedPrecisionForce and its former name SinglePrecisionForce
    bool mixed_precision_force{def_mixed_precision_force};
    
    /// Number of fermion integration levels
    int nlevels() const
    {
      return 1+nested_steps.size();
    }
    
    /// Pseudofermion counts for the sea flavours
    std::vector<int> npseudo_fs=
      std::vector<int>(def_npseudo_fs_size);
    
    /// Default value for hessian_free
    static constexpr bool def_hessian_free{false};
    
    /// Default value for id_sea_theory
    static constexpr int def_id_sea_theory{0};
    
    /// Default value for ntraj_tot
    static constexpr int def_ntraj_tot{100};
    
    /// Default value for skip_mtest_ntraj
    static constexpr int def_skip_mtest_ntraj{30};
    
    /// Default value for traj_length
    static constexpr double def_traj_length{1.0};
    
    /// Default value for pf_action_residue
    static constexpr double def_pf_action_residue{1e-16};
    
    /// Default value for md_residues
    static constexpr double def_md_residue{1e-8};
    
    /// Default value for chrono_max_dims, no forecast
    static constexpr int def_chrono_max_dim{0};
    
    /// Default value for nmd_steps
    static constexpr int def_nmd_steps{11};
    
    /// Default value for ngauge_substeps
    static constexpr int def_ngauge_substeps{5};
    
    /// Default value for diagnostics_force_each
    static constexpr int def_diagnostics_force_each{0};
    
    /// Default value for diagnostics_force_path
    static constexpr const char* def_diagnostics_force_path{"diagnostics_force.txt"};
    
    /// Default value for check_reversibility_each
    static constexpr int def_check_reversibility_each{100};
    
    /// Default value for reversibility_check_data_path
    static constexpr const char* def_reversibility_check_data_path{"reversibility_check.dat"};
    
    /// Default value for reversibility_report_path
    static constexpr const char* def_reversibility_report_path{"reversibility_report.txt"};
    
    /// Default value for preserve_reversibility_check
    static constexpr bool def_preserve_reversibility_check{false};
    
    /// Default value for mixed_precision_force
    static constexpr bool def_mixed_precision_force{false};
    
    /// Default number of explicitly supplied pseudofermion counts
    static constexpr size_t def_npseudo_fs_size{0};
    
    int master_fprintf(FILE *fout,int full) {return nissa::master_fprintf(fout,"%s",get_str().c_str());}
    std::string get_str(int full=false)
    {
      std::ostringstream os;
      
      if(full or is_nonstandard())
	{
	  os<<"Evolution\n";
          if(full or hessian_free!=def_hessian_free) os<<" Integrator = "<<(hessian_free?"HessianFree":"Omelyan")<<"\n";
	  os<<step_tuning.get_str(full);
          if(full or diagnostics_force_each!=def_diagnostics_force_each) os<<" DiagnosticsForceEach\t=\t"<<diagnostics_force_each<<"\n";
          if(full or diagnostics_force_path!=def_diagnostics_force_path) os<<" DiagnosticForcePath\t=\t\""<<diagnostics_force_path<<"\"\n";
	  if(full or id_sea_theory!=def_id_sea_theory) os<<" IdSeaTheory\t=\t"<<id_sea_theory<<"\n";
	  if(full or ntraj_tot!=def_ntraj_tot) os<<" NTrajTot\t=\t"<<ntraj_tot<<"\n";
	  if(full or skip_mtest_ntraj!=def_skip_mtest_ntraj) os<<" SkipMetro\t=\t"<<skip_mtest_ntraj<<"\n";
	  if(full or traj_length!=def_traj_length) os<<" TrajLength\t=\t"<<traj_length<<"\n";
	  if(full or pf_action_residue!=def_pf_action_residue) os<<" ActResidue\t=\t"<<pf_action_residue<<"\n";
	  if(md_residues.size()!=1)
	    {
	      os<<" MdResidue\t=\t{";
	      for(size_t i=0;i<md_residues.size();i++)
		os<<(i?",":"")<<md_residues[i];
	      os<<"}\n";
	    }
	  else
	    if(full or md_residues.front()!=def_md_residue) os<<" MdResidue\t=\t"<<md_residues.front()<<"\n";
	  if(chrono_max_dims.size()!=1)
	    {
	      os<<" ChronoMaxDim\t=\t{";
	      for(size_t i=0;i<chrono_max_dims.size();i++)
		os<<(i?",":"")<<chrono_max_dims[i];
	      os<<"}\n";
	    }
	  else
	    if(full or chrono_max_dims.front()!=def_chrono_max_dim) os<<" ChronoMaxDim\t=\t"<<chrono_max_dims.front()<<"\n";
	  if(full or check_reversibility_each!=def_check_reversibility_each) os<<" CheckReversibilityEach\t=\t"<<check_reversibility_each<<"\n";
	  if(full or reversibility_check_data_path!=def_reversibility_check_data_path) os<<" ReversibilityCheckDataPath\t=\t\""<<reversibility_check_data_path<<"\"\n";
	  if(full or reversibility_report_path!=def_reversibility_report_path) os<<" ReversibilityReportPath\t=\t\""<<reversibility_report_path<<"\"\n";
	  if(full or preserve_reversibility_check!=def_preserve_reversibility_check) os<<" PreserveReversibilityCheck\t=\t"<<preserve_reversibility_check<<"\n";
	  if(full or mixed_precision_force!=def_mixed_precision_force) os<<" MixedPrecisionForce\t=\t"<<mixed_precision_force<<"\n";
	  if(not nested_steps.empty())
	    {
	      os<<" NSteps\t\t=\t{"<<nmd_steps;
	      for(const int steps : nested_steps)
		os<<","<<steps;
	      os<<"}\n";
	    }
	  else
	    if(full or nmd_steps!=def_nmd_steps) os<<" NSteps\t\t=\t"<<nmd_steps<<"\n";
	  if(full or ngauge_substeps!=def_ngauge_substeps) os<<" NSubSteps\t=\t"<<ngauge_substeps<<"\n";
	  if(full or npseudo_fs.size()!=def_npseudo_fs_size)
	    {
	      os<<" NPseudoFerms\t=\t{";
	      if(npseudo_fs.size()) os<<npseudo_fs[0];
	      for(size_t i=1;i<npseudo_fs.size();i++) os<<","<<npseudo_fs[i];
	      os<<"}\n";
	    }
	}
      
      return os.str();
    }
    
    int is_nonstandard()
    {
      return
        hessian_free!=def_hessian_free or
        step_tuning.is_nonstandard() or
        diagnostics_force_each!=def_diagnostics_force_each or
        diagnostics_force_path!=def_diagnostics_force_path or
        id_sea_theory!=def_id_sea_theory or
        ntraj_tot!=def_ntraj_tot or
        skip_mtest_ntraj!=def_skip_mtest_ntraj or
        traj_length!=def_traj_length or
        pf_action_residue!=def_pf_action_residue or
        md_residues!=std::vector<double>{def_md_residue} or
        chrono_max_dims!=std::vector<int>{def_chrono_max_dim} or
        check_reversibility_each!=def_check_reversibility_each or
        reversibility_check_data_path!=def_reversibility_check_data_path or
        reversibility_report_path!=def_reversibility_report_path or
        preserve_reversibility_check!=def_preserve_reversibility_check or
        mixed_precision_force!=def_mixed_precision_force or
        nmd_steps!=def_nmd_steps or
        not nested_steps.empty() or
        ngauge_substeps!=def_ngauge_substeps or
        npseudo_fs.size()!=def_npseudo_fs_size;
    }

  };
  
  struct conf_pars_t
  {
    std::string path;
    std::string store_path;
    int store_each;
    int store_running;
    start_conf_cond_t start_cond;
    
    std::string def_path() const
    {
      return "conf";
    }
    
    std::string def_store_path() const
    {
      return "stored_conf.%08d";
    }
    
    int def_store_each() const
    {
      return 10;
    }
    
    int def_store_running() const
    {
      return 1;
    }
    
    start_conf_cond_t def_start_cond() const
    {
      return COLD_START_COND;
    }
        
    int master_fprintf(FILE *fout,
		       const bool& full) const
    {
      return nissa::master_fprintf(fout,"%s",get_str().c_str());
    }
    
    std::string get_str(const bool full=false) const
    {
      std::ostringstream os;
      
      if(full||is_nonstandard())
	{
	  os<<"GaugeConf\n";
	  if(full||path!=def_path()) os<<" Path\t\t=\t\""<<path<<"\"\n";
	  if(full||store_path!=def_store_path()) os<<" StorePath\t=\t\""<<store_path<<"\"\n";
	  if(full||store_each!=def_store_each()) os<<" StoreEach\t=\t"<<store_each<<"\n";
	  if(full||store_running!=def_store_running()) os<<" StoreRunning\t=\t"<<store_running<<"\n";
	  if(full||start_cond!=def_start_cond())
	    {
	      os<<" StartCond\t=\t";
	      if(start_cond==HOT_START_COND) os<<"HOT";
	      if(start_cond==COLD_START_COND) os<<"COLD";
	      if(start_cond==UNSPEC_START_COND) CRASH("unspecified start cond");
	      os<<"\n";
	    }
	}
      
      return os.str();
    }
    
    int is_nonstandard() const
    {
      return
	path!=def_path()||
	store_path!=def_store_path()||
	store_each!=def_store_each()||
	store_running!=def_store_running()||
	start_cond!=def_start_cond();
    }
    
    conf_pars_t() :
      path(def_path()),
      store_path(def_store_path()),
      store_each(def_store_each()),
      store_running(def_store_running()),
      start_cond(def_start_cond()) {}
  };
  
  /////////////////////////////
  
  /// Own one pseudofermion on the parity required by its discretization
  struct pseudofermion_t
  {
    /// Staggered pseudofermion on even sites
    using Stag=EvnField<color>;
    
    /// Wilson Schur pseudofermion on odd sites
    using Wilson=OddField<spincolor>;
    
    /// Exactly one concrete field owns the pseudofermion storage
    using Storage=std::variant<Stag,Wilson>;
    
    Storage field;
    
    /// Construct the selected field directly, without an empty or dummy alternative
    pseudofermion_t(const ferm_discretiz::name_t discretiz,
                    const char* name="pf") :
      field{ferm_discretiz::is_stag(discretiz)?
            Storage{std::in_place_type<Stag>,name,WITH_HALO}:
            Storage{std::in_place_type<Wilson>,name,WITH_HALO}}
    {
    }
    
    /// Generate noise on the physical pseudofermion parity
    void fill(const rnd_t rtype=RND_GAUSS,
              const int twall=-1,
              const int dir=0)
    {
      std::visit([rtype,twall,dir](auto& value)
      {
        using Field=std::decay_t<decltype(value)>;
        constexpr int parity=(Field::fieldCoverage==EVEN_SITES)?EVN:ODD;
        generate_fully_undiluted_eo_source(value.template castFieldCoverage<EVEN_OR_ODD_SITES,true>(),rtype,twall,parity,dir);
      },field);
    }
    
    /// Normalize from a pseudofermion with the same discretization
    double normalize(const pseudofermion_t& other,
                     const double norm=1.0)
    {
      return std::visit([&other,norm](auto& value)
      {
        using Field=std::decay_t<decltype(value)>;
        return value.normalize(std::get<Field>(other.field),norm);
      },field);
    }
    
    /// Normalize this pseudofermion to the requested norm
    double normalize(const double norm=1.0)
    {
      return std::visit([norm](auto& value)
      {
        return value.normalize(norm);
      },field);
    }
    
    /// Compute the real scalar product with the same discretization
    double scal_prod_with(const pseudofermion_t& other) const
    {
      return std::visit([&other](const auto& value)
      {
        using Field=std::decay_t<decltype(value)>;
        return value.realPartOfScalarProdWith(std::get<Field>(other.field));
      },field);
    }
    
    /// Return the squared norm
    double norm2() const
    {
      return std::visit([](const auto& value)
      {
        return value.norm2();
      },field);
    }
  };
  
  /// Evolve an RHMC proposal and optionally write its replay data to the supplied staging path
  double multipseudo_rhmc_step(EoField<quad_su3>& out_conf,
			       const EoField<quad_su3>& in_conf,
			       theory_pars_t &theory_pars,
			       hmc_evol_pars_t &simul_pars,
			       std::vector<rat_approx_t> &rat_appr,
			       const int itraj,
			       const bool reversibility_check_in_progress=false,
			       const std::string& staged_checkpoint_path={},
			       ForceDiagnostics* measured=nullptr);

}

#endif
