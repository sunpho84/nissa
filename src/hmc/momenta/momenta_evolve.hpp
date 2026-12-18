#ifndef _MOMENTA_EVOLVE_HPP
#define _MOMENTA_EVOLVE_HPP

#include "base/field.hpp"
#include "new_types/su3.hpp"

namespace nissa
{
  void evolve_lx_momenta_with_force(LxField<quad_su3>& H,
				    const LxField<quad_su3>& F,
				    const double& dt);

  /// Update even/odd momenta using a precomputed force
  void evolve_eo_momenta_with_force(EoField<quad_su3>& H,
                                    const EoField<quad_su3>& F,
                                    const double dt);

  /// Build a temporary lx gauge configuration by shifting links along a projected force
  void displace_lx_conf_with_force(LxField<quad_su3>& displaced,
                                   const LxField<quad_su3>& conf,
                                   const LxField<quad_su3>& F,
                                   const double epsilon);

  /// Build a temporary even/odd gauge configuration by shifting links along a projected force
  void displace_eo_conf_with_force(EoField<quad_su3>& displaced,
                                   const EoField<quad_su3>& conf,
                                   const EoField<quad_su3>& F,
                                   const double epsilon);
  
  void evolve_lx_conf_with_momenta(LxField<quad_su3>& lx_conf,
				   const LxField<quad_su3>& H,
				   const double& dt);
}

#endif
