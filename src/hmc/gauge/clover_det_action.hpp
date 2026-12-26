#ifndef _CLOVER_DET_ACTION_HPP
#define _CLOVER_DET_ACTION_HPP

#include "base/field.hpp"
#include "hmc/quark_pars.hpp"

namespace nissa
{
  /// Gauge-dependent local determinant of the eliminated even block, scaled by deg/2 of each flavour
  ///
  /// The contribution of each flavour is stored in flavourActions, when given
  double clover_det_action(const std::vector<quark_content_t>& quarks,
                           EoField<quad_su3>& conf,
                           const std::vector<EoField<quad_u1>>& phases,
                           std::vector<double>* flavourActions=nullptr);
}

#endif
