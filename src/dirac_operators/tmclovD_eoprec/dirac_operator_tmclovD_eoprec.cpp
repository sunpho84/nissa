#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <dirac_operators/tmclovD_eoprec/dirac_operator_tmclovD_eoprec.hpp>
#include <dirac_operators/tmD_eoprec/dirac_operator_tmD_eoprec_portable.hpp>
#include <operations/su3_paths/clover_term.hpp>

namespace nissa
{
  //Refers to the doc: "doc/eo_inverter.lyx" for explenations
  
  //implement ee or oo part of Dirac operator, equation(3)
  /// Inverse
  template <typename O,
	    typename C,
	    typename I>
  void tmclovDee_or_oo_eos(O&& out,
			   const double& kappa,
			   const C& Cl,
			   const bool& dag,
			   double mu,
			   const I& in)
  {
    if(dag) mu=-mu;
    
    if(in==out) CRASH("in==out!");
    
    PAR(0,locVolh,
	CAPTURE(mu,kappa,
		TO_WRITE(out),
		TO_READ(Cl),
		TO_READ(in)),
	X,
	{
	  apply_point_twisted_clover_term_to_halfspincolor(out[X],+mu,kappa,Cl[X],in[X],0,true);
	  apply_point_twisted_clover_term_to_halfspincolor(out[X],-mu,kappa,Cl[X],in[X],NDIRAC/2,true);
	});
  }
  
  //implement Koo defined in equation (7)
  template <typename F>
  void tmclovDkern_eoprec_eos(OddField<SpinColor<F>>& out,
			      EvnField<SpinColor<F>>& tmp,
			      const EoField<QuadSu3<F>>& conf,
			      const double& kappa,
			      const AnisDopPars& anisDopPars,
			      const OddField<CloverTerm<F>>& Cl_odd,
			      const EvnField<InvCloverTerm<F>>& invCl_evn,
			      const bool& dag,
			      const double& mu,
			      const OddField<SpinColor<F>>& in)
  {
    /// Improve
    EvnField<SpinColor<F>>& outAsEvnTmp=out.template castFieldCoverage<EVEN_SITES>();
    // EvnField<spincolor>& tmpEvn=extTmp.castFieldCoverage<EVEN_SITES>();
    // OddField<spincolor>& tmpOdd=extTmp.castFieldCoverage<ODD_SITES>();
    tmn2Deo_or_tmn2Doe_eos(outAsEvnTmp,conf,anisDopPars,in);
    inv_tmclovDee_or_oo_eos(tmp,invCl_evn,dag,outAsEvnTmp);
    tmn2Deo_or_tmn2Doe_eos(out,conf,anisDopPars,tmp);
    
    tmclovDee_or_oo_eos(tmp.template castFieldCoverage<ODD_SITES>(),kappa,Cl_odd,dag,mu,in);
    
    tmDkern_eoprec_eos_put_together_and_include_gamma5(out,tmp.template castFieldCoverage<ODD_SITES>());
  }
  
  //square of Koo
  template <typename F>
  void tmclovDkern_eoprec_square_eos(OddField<SpinColor<F>>& out,
				     OddField<SpinColor<F>>& temp1,
				     EvnField<SpinColor<F>>& temp2,
				     const EoField<QuadSu3<F>>& conf,
				     const double& kappa,
				     const AnisDopPars& anisDopPars,
				     const OddField<CloverTerm<F>>& Cl_odd,
				     const EvnField<InvCloverTerm<F>>& invCl_evn,
				     const double& mu,
				     const OddField<SpinColor<F>>& in)
  {
    tmclovDkern_eoprec_eos(temp1,temp2,conf,kappa,anisDopPars,Cl_odd,invCl_evn,true,  mu,in   );
    tmclovDkern_eoprec_eos(out,  temp2,conf,kappa,anisDopPars,Cl_odd,invCl_evn,false, mu,temp1);
  }
  
#define INSTANTIATE_TMCLOVDKERN(F)					\
  template void tmclovDkern_eoprec_eos<F>(OddField<SpinColor<F>>&,	\
					  EvnField<SpinColor<F>>&,	\
					  const EoField<QuadSu3<F>>&,	\
					  const double&,		\
					  const AnisDopPars&,		\
					  const OddField<CloverTerm<F>>&, \
					  const EvnField<InvCloverTerm<F>>&, \
					  const bool&,			\
					  const double&,		\
					  const OddField<SpinColor<F>>&); \
  template void tmclovDkern_eoprec_square_eos<F>(OddField<SpinColor<F>>&, \
						 OddField<SpinColor<F>>&, \
						 EvnField<SpinColor<F>>&, \
						 const EoField<QuadSu3<F>>&, \
						 const double&,		\
						 const AnisDopPars&,	\
						 const OddField<CloverTerm<F>>&, \
						 const EvnField<InvCloverTerm<F>>&, \
						 const double&,		\
						 const OddField<SpinColor<F>>&)
  
  INSTANTIATE_TMCLOVDKERN(double);
  INSTANTIATE_TMCLOVDKERN(float);
  
#undef INSTANTIATE_TMCLOVDKERN
}
