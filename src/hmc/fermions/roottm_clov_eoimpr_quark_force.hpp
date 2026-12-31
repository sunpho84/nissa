#ifndef _ROOTTM_CLOV_EOIMPR_QUARK_FORCE_HPP
#define _ROOTTM_CLOV_EOIMPR_QUARK_FORCE_HPP

#include "base/field.hpp"
#include "hmc/quark_pars.hpp"
#include "new_types/su3.hpp"
#include "new_types/rat_approx.hpp"

#include <optional>

namespace nissa
{
  /// Accumulate -2*weight*Re X_o^dagger*delta K_+*Y_o, K_+ taking the twisted mass of the even
  /// inverse, reconstructing the even parts of X and Y with it
  ///
  /// The clover part goes to the gradient, if present, to be pulled through the clover loops
  /// by the caller
  void summ_tmclov_kernel_derivative(EoField<quad_su3>& F,
                                     std::optional<EoField<clover_term_t>>& cloverGradient,
                                     const EoField<quad_su3>& conf,
                                     const EoField<quad_u1>& u1b,
                                     const EvnField<inv_clover_term_t>& inverse,
                                     const OddField<spincolor>& Xodd,
                                     const OddField<spincolor>& Yodd,
                                     const double weight);
  
  /// Accumulate the derivative of the rational pseudofermion action, hopping and clover terms, on final smeared links
  ///
  /// With addDeterminant the even-block determinant derivative is included too: pass it
  /// once per pair. Pull back fixed boundary/background phases; leave smearing remap and
  /// final link/TA to the caller. With useMixedPrec the shifted solves run in FP32 and are
  /// verified in FP64
  void summ_the_roottm_clov_eoimpr_quark_force(EoField<quad_su3>& F,
                                             EoField<quad_su3>& conf,
                                             const OddField<spincolor>& pf,
                                             const EoField<quad_u1>& u1b,
                                             const rat_approx_t& appr,
                                             const quark_content_t& q,
                                             const double residue,
                                             const bool addDeterminant,
                                             const bool useMixedPrec=false);
}

#endif
