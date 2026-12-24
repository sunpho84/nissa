#ifndef _CG_INVERT_STD2EE_M2_HPP
#define _CG_INVERT_STD2EE_M2_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <optional>

#include "base/field.hpp"
#include "dirac_operators/stD/dirac_operator_stD.hpp"
#include "inverters/templates/cg_invert_template_threaded.hpp"
#include "new_types/su3.hpp"

namespace nissa
{
  /// Solve (D^2+m2)_ee sol = source with CG
  template <typename F>
  void inv_stD2ee_m2_cg(EvnField<Color<F>>& sol,
			const std::optional<EvnField<Color<F>>>& guess,
			const EoField<QuadSu3<F>>& conf,
			const double& m2,
			const int& niter,
			const double& residue,
			const EvnField<Color<F>>& source)
  {
    OddField<Color<F>> temp("temp",WITH_HALO);
    
    cg_invert(sol,
	      guess,
	      ApplyStD2eeM2Functor<F>(conf,temp,m2),
	      niter,
	      residue,
	      source);
  }
}

#endif
