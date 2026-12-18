#ifndef _MULTIPSEUDO_RHMC_STEP_HPP
#define _MULTIPSEUDO_RHMC_STEP_HPP

#include "base/random.hpp"
#include "step_tuning.hpp"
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
    
    /// Squared relative residue for force inversions
    double md_residue{def_md_residue};
    
    /// Outer integration steps per trajectory
    int nmd_steps{def_nmd_steps};
    
    /// Gauge substeps per outer half-step
    int ngauge_substeps{def_ngauge_substeps};
    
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
    
    /// Solve the staggered force systems in single precision with double-precision verification and cleanup
    bool single_precision_force{def_single_precision_force};
    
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
    
    /// Default value for md_residue
    static constexpr double def_md_residue{1e-8};
    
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
    
    /// Default value for single_precision_force
    static constexpr bool def_single_precision_force{false};
    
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
	  if(full or md_residue!=def_md_residue) os<<" MdResidue\t=\t"<<md_residue<<"\n";
	  if(full or check_reversibility_each!=def_check_reversibility_each) os<<" CheckReversibilityEach\t=\t"<<check_reversibility_each<<"\n";
	  if(full or reversibility_check_data_path!=def_reversibility_check_data_path) os<<" ReversibilityCheckDataPath\t=\t\""<<reversibility_check_data_path<<"\"\n";
	  if(full or reversibility_report_path!=def_reversibility_report_path) os<<" ReversibilityReportPath\t=\t\""<<reversibility_report_path<<"\"\n";
	  if(full or preserve_reversibility_check!=def_preserve_reversibility_check) os<<" PreserveReversibilityCheck\t=\t"<<preserve_reversibility_check<<"\n";
	  if(full or single_precision_force!=def_single_precision_force) os<<" SinglePrecisionForce\t=\t"<<single_precision_force<<"\n";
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
        md_residue!=def_md_residue or
        check_reversibility_each!=def_check_reversibility_each or
        reversibility_check_data_path!=def_reversibility_check_data_path or
        reversibility_report_path!=def_reversibility_report_path or
        preserve_reversibility_check!=def_preserve_reversibility_check or
        single_precision_force!=def_single_precision_force or
        nmd_steps!=def_nmd_steps or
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
  
  //to hold rhmc fields
  struct pseudofermion_t
  {
    int is_stag;
    
    EvnField<color>* stag{};
    OddField<spincolor>* Wils{};
    
    /// Generate noise on the physical pseudofermion parity
    void fill(const rnd_t& rtype=RND_GAUSS,
	      const int& twall=-1,
	      const int& dir=0)
    {
      if(is_stag)
	generate_fully_undiluted_eo_source(stag->castFieldCoverage<EVEN_OR_ODD_SITES,true>(),rtype,twall,EVN,dir);
      else
	generate_fully_undiluted_eo_source(Wils->castFieldCoverage<EVEN_OR_ODD_SITES,true>(),rtype,twall,ODD,dir);
    }
    
    double normalize(const pseudofermion_t& other_vector,
		     const double& norm=1.0)
    {
      if(is_stag)
	return stag->normalize(*other_vector.stag,norm);
      else
	return Wils->normalize(*other_vector.Wils,norm);
    }
    
    double normalize(const double& norm=1.0)
    {
      if(is_stag)
	return stag->normalize(norm);
      else
	return Wils->normalize(norm);
    }
    
    //scalar product with another vector
    double scal_prod_with(const pseudofermion_t& oth) const
    {
      double res;
      
      if(is_stag)
	res=stag->realPartOfScalarProdWith(*oth.stag);
      else
	res=Wils->realPartOfScalarProdWith(*oth.Wils);
      
      return res;
    }
    
    //return the squared norm
    double norm2() const
    {
      return scal_prod_with(*this);
    }
    
    //allocate and mark size
    void create(const ferm_discretiz::name_t& discretiz,
		const char *name="pf")
    {
      is_stag=ferm_discretiz::is_stag(discretiz);
      
      if(is_stag)
	stag=new EvnField<color>("stag",WITH_HALO);
      else
	Wils=new OddField<spincolor>("Wils",WITH_HALO);
    }
    
    pseudofermion_t(const ferm_discretiz::name_t regul,
		    const char *name="pf")
    {
      create(regul,name);
    }
    
    pseudofermion_t() :
      stag(nullptr),
      Wils{nullptr}
    {
    }
    
    ~pseudofermion_t()
    {
      destroy();
    }
    
    void destroy()
    {
      if(stag) delete stag;
      if(Wils) delete Wils;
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
			       const std::string& staged_checkpoint_path={});

}

#endif
