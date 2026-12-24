#pragma once

#include "base/field.hpp"
#include "base/vectors.hpp"
#include "communicate/borders.hpp"
#include "new_types/su3_op.hpp"
#include "threads/threads.hpp"

#include <dirac_operators/tmD_eoprec/dirac_operator_tmD_eoprec_portable.hpp>

namespace nissa
{
  //Refers to the doc: "doc/eo_inverter.lyx" for explenations
  
  //implement Koo defined in equation (7)
  void tmDkern_eoprec_eos(OddField<spincolor>& out,
			  EvnField<spincolor>& temp,
			  const EoField<quad_su3>& conf,
			  const double& kappa,
			  const AnisDopPars& anisDopPars,
			  const double& mu,
			  const OddField<spincolor>& in)
  {
    tmn2Deo_or_tmn2Doe_eos(out.castFieldCoverage<EVEN_SITES>(),conf,anisDopPars,in);
    inv_tmDee_or_oo_eos(temp,kappa,mu,out);
    tmn2Deo_or_tmn2Doe_eos(out,conf,anisDopPars,temp);
    
    tmDee_or_oo_eos(temp,kappa,mu,in);
    
    tmDkern_eoprec_eos_put_together_and_include_gamma5(out,temp.castFieldCoverage<ODD_SITES>());
  }
  
  //square of Koo
  void tmDkern_eoprec_square_eos(OddField<spincolor>& out,
				 OddField<spincolor>& temp1,
				 EvnField<spincolor>& temp2,
				 const EoField<quad_su3>& conf,
				 const double& kappa,
				 const AnisDopPars& anisDopPars,
				 const double& mu,
				 const OddField<spincolor>& in)
  {
    tmDkern_eoprec_eos(temp1,temp2,conf,kappa,anisDopPars,-mu, in   );
    tmDkern_eoprec_eos(out,  temp2,conf,kappa,anisDopPars,+mu, temp1);
  }
}
