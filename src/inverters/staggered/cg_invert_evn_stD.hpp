#ifndef _CG_INVERT_EVN_STD_HPP
#define _CG_INVERT_EVN_STD_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <optional>

#include "base/field.hpp"
#include "dirac_operators/stD/dirac_operator_stD.hpp"
#include "inverters/staggered/cg_invert_stD2ee_m2.hpp"

namespace nissa
{
  /// Solve the even component with the requested full Dirac relative squared tolerance
  template <typename F>
  void inv_evn_stD_cg(EvnField<Color<F>>& sol,
		      const std::optional<EvnField<Color<F>>>& guess,
		      const EoField<QuadSu3<F>>& conf,
		      const double& m,
		      const int& niter,
		      const double& residue,
		      const EoField<Color<F>>& source)
  {
    //apply the dagger ...
    EvnField<Color<F>> temp("temp",WITH_HALO);
    evn_apply_stD_dag(temp,conf,m,source);
    
    // Let c=(D^dagger b)_even and A=(D^dagger D)_even,even
    // Odd-site reconstruction gives (b-Dx)_even=(c-A*x_even)/m
    // Convert the full relative squared tolerance to the reduced system's normalization
    const double sourceNorm2=static_cast<double>(source.norm2());
    const double reducedSourceNorm2=static_cast<double>(temp.norm2());
    const double reducedResidue=residue*m*m*(sourceNorm2/reducedSourceNorm2);
    
    //and invert the DD^+
    inv_stD2ee_m2_cg(sol,guess,conf,m*m,niter,reducedResidue,temp);
  }
}

#endif
