#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <optional>

#include "hmc/fermions/roottm_clov_eoimpr_quark_force.hpp"
#include "hmc/fermions/tmclov_exact_factors.hpp"
#include "hmc/fermions/tmclov_kernel.hpp"
#include "hmc/gauge/clover_det_force.hpp"

namespace nissa
{
  void generate_tmclov_exact_factor_pseudofermion(OddField<spincolor>& pf,
						  EoField<quad_su3>& conf,
						  const EoField<quad_u1>& u1b,
						  const FermionFactor& factor,
						  const quark_content_t& q,
						  const double& residue,
						  const OddField<spincolor>& eta)
  {
    const TmclovPhasedLinks links(conf,u1b,q.cSW);
    const TmclovKernel num(links,q,factor.massNum);
    if(factor.ratio)
      {
	const TmclovKernel den(links,q,factor.massDen);
	OddField<spincolor> temporary("exact factor temporary",WITH_HALO);
	num.apply(temporary,false,eta);
	den.invert(pf,residue,temporary);
      }
    else
      num.apply(pf,false,eta);
  }
  
  double compute_tmclov_exact_factor_action(EoField<quad_su3>& conf,
					    const EoField<quad_u1>& u1b,
					    const FermionFactor& factor,
					    const quark_content_t& q,
					    const double& residue,
					    const OddField<spincolor>& pf)
  {
    const TmclovPhasedLinks links(conf,u1b,q.cSW);
    
    // The source of the numerator inverse is K_+(mu_1)*phi for the ratio, phi otherwise
    const TmclovKernel num(links,q,factor.massNum);
    OddField<spincolor> source("exact factor source",WITH_HALO);
    if(factor.ratio)
      {
	const TmclovKernel den(links,q,factor.massDen);
	den.apply(source,false,pf);
      }
    else
      source=pf;
    
    OddField<spincolor> solution("exact factor solution",WITH_HALO);
    num.invert(solution,residue,source);
    
    return solution.norm2();
  }
  
  void summ_the_tmclov_exact_factor_force(EoField<quad_su3>& F,
					  EoField<quad_su3>& conf,
					  const OddField<spincolor>& pf,
					  const EoField<quad_u1>& u1b,
					  const FermionFactor& factor,
					  const quark_content_t& q,
					  const double residue,
					  const bool addDeterminant,
					  const bool useMixedPrec)
  {
    const TmclovPhasedLinks links(conf,u1b,q.cSW);
    
    // S=chi^dagger*A(mu)^-1*chi with chi=K_+(mu_1)*phi, or phi for the plain factor, so that with
    // Z=A(mu)^-1*chi and Y=K_-(mu)*Z, delta S=-2*Re Z^dagger*delta K_+(mu)*Y+2*Re Z^dagger*delta K_+(mu_1)*phi
    const TmclovKernel num(links,q,factor.massNum);
    std::optional<TmclovKernel> den;
    OddField<spincolor> chi("exact factor chi",WITH_HALO);
    if(factor.ratio)
      {
	den.emplace(links,q,factor.massDen);
	den->apply(chi,false,pf);
      }
    else
      chi=pf;
    
    OddField<spincolor> Z("exact factor Z",WITH_HALO);
    num.invertSquare(Z,residue,useMixedPrec,chi);
    OddField<spincolor> Y("exact factor Y",WITH_HALO);
    num.apply(Y,true,Z);
    
    std::optional<EoField<clover_term_t>> cloverGradient;
    if(q.cSW!=0)
      {
	cloverGradient.emplace("exact factor clover gradient");
	cloverGradient->reset();
	
	// The even-block determinant stays at the mass of the flavour
	if(addDeterminant)
	  {
	    if(factor.massNum==q.mass)
	      add_clover_determinant_gradient(*cloverGradient,num.inverse,q.deg/2.0);
	    else
	      add_clover_determinant_gradient(*cloverGradient,TmclovKernel(links,q,q.mass).inverse,q.deg/2.0);
	  }
      }
    
    summ_tmclov_kernel_derivative(F,cloverGradient,conf,u1b,num.inverse,Z,Y,1.0);
    if(den)
      summ_tmclov_kernel_derivative(F,cloverGradient,conf,u1b,den->inverse,Z,pf,-1.0);
    
    if(cloverGradient)
      add_clover_gradient_force(F,conf,u1b,*cloverGradient,q.cSW);
  }
}
