#ifndef _CLOVER_DET_FORCE_HPP
#define _CLOVER_DET_FORCE_HPP

#include "base/field.hpp"
#include "hmc/quark_pars.hpp"

namespace nissa
{
  /// Add the Schur pseudofermion derivative through the clover loops to the unprojected force
  void add_clover_pseudofermion_force(EoField<quad_su3>& force,
                                      const EoField<quad_su3>& phasedConf,
                                      const EoField<quad_u1>& phase,
                                      const double cSW,
                                      const EoField<spincolor>& X,
                                      const EoField<spincolor>& Y);
  
  /// Add the even-block determinant derivative through the same clover loops
  void add_clover_determinant_force(EoField<quad_su3>& force,
                                    EoField<quad_su3>& conf,
                                    const EoField<quad_u1>& phase,
                                    const quark_content_t& q);
}

#endif
