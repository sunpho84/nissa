#ifndef _CLOVER_DET_FORCE_HPP
#define _CLOVER_DET_FORCE_HPP

#include "base/field.hpp"
#include "hmc/quark_pars.hpp"

namespace nissa
{
  /// Add the clover derivative of the Schur pseudofermion action to the unprojected force
  ///
  /// X and Y are the solutions of the twisted-clover force on the phased links; with
  /// includeDeterminant the even-block determinant derivative, built from the same
  /// even inverse, goes through the clover loops in the same pass
  void add_clover_force(EoField<quad_su3>& force,
                        const EoField<quad_su3>& phasedConf,
                        const EoField<quad_u1>& phase,
                        const double cSW,
                        const EoField<spincolor>& X,
                        const EoField<spincolor>& Y,
                        const EvnField<inv_clover_term_t>& inverse,
                        const bool includeDeterminant);
  
  /// Add the even-block determinant derivative through the same clover loops
  void add_clover_determinant_force(EoField<quad_su3>& force,
                                    EoField<quad_su3>& conf,
                                    const EoField<quad_u1>& phase,
                                    const quark_content_t& q);
}

#endif
