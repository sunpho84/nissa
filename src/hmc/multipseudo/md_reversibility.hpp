#ifndef _MD_REVERSIBILITY_HPP
#define _MD_REVERSIBILITY_HPP

#include <optional>

#include "multipseudo_rhmc_step.hpp"

namespace nissa
{
  /// Reference configuration for a pending backward test
  struct MdReversibilityState
  {
    /// Original configuration before the forward trajectory
    std::optional<EoField<quad_su3>> initial_conf;
    
    /// Forward integration step count
    int nsteps{0};

    /// Forward gauge substeps, zero indicates an older checkpoint
    int substeps{0};

    /// Forward choice of integration scheme
    bool hessian_free{false};
    
    /// Forward steps of the nested fermion levels, empty for one level or an older checkpoint
    std::vector<int> nested_steps;
  };
  
  /// Store the original configuration, pseudofermions, forward endpoint and final momenta
  void write_reversibility_data(const EoField<quad_su3>& initial_conf,
				const EoField<quad_su3>& endpoint_conf,
				const EoField<quad_su3>& H,
				const std::vector<std::vector<pseudofermion_t>>& pf,
				const std::string& path,
				const hmc_evol_pars_t& settings);
  
  /// Load the saved fields into the allocated workspace
  void load_reversibility_start(MdReversibilityState& state,
				EoField<quad_su3>& endpoint_conf,
				EoField<quad_su3>& H,
				std::vector<std::vector<pseudofermion_t>>& pf,
				const std::string& path);
  
  /// Report the return error and archive or remove the completed checkpoint
  void finish_reversibility_check(const MdReversibilityState& state,
				  EoField<quad_su3>& returned_conf,
				  const int trajectory,
				  const std::string& path,
				  const std::string& report_path,
				  const bool preserve);
}

#endif
