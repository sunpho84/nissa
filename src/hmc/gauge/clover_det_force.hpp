#ifndef _CLOVER_DET_FORCE_HPP
#define _CLOVER_DET_FORCE_HPP

#include "base/field.hpp"
#include "hmc/quark_pars.hpp"

namespace nissa
{
  /// Accumulate the weighted gradient of the Schur pseudofermion action with respect to the clover components
  ///
  /// X and Y are the solutions of the twisted-clover force for one pole, on the phased links
  void add_clover_pseudofermion_gradient(EoField<clover_term_t>& gradient,
                                         const EoField<spincolor>& X,
                                         const EoField<spincolor>& Y,
                                         const double weight);
  
  /// Accumulate the weighted gradient of the pair even-block determinant action with respect to the clover components
  ///
  /// A flavour of degeneracy deg takes weight deg/2
  void add_clover_determinant_gradient(EoField<clover_term_t>& gradient,
                                       const EvnField<inv_clover_term_t>& inverse,
                                       const double weight);
  
  /// Add to the unprojected force the derivative carried by the clover gradient, through the clover loops
  void add_clover_gradient_force(EoField<quad_su3>& force,
                                 const EoField<quad_su3>& phasedConf,
                                 const EoField<quad_u1>& phase,
                                 const EoField<clover_term_t>& gradient,
                                 const double cSW);
  
  /// Add the even-block determinant derivative of the flavour through the clover loops
  void add_clover_determinant_force(EoField<quad_su3>& force,
                                    EoField<quad_su3>& conf,
                                    const EoField<quad_u1>& phase,
                                    const quark_content_t& q);
}

#endif
