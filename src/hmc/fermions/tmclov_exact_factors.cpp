#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <optional>

#include "hmc/fermions/roottm_clov_eoimpr_quark_force.hpp"
#include "hmc/fermions/tmclov_exact_factors.hpp"
#include "hmc/fermions/tmclov_kernel.hpp"
#include "hmc/gauge/clover_det_force.hpp"
#include "inverters/twisted_clover/cg_invert_tmclovD_eoprec.hpp"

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
	den.invert(pf,residue,false,temporary);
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
    num.invert(solution,residue,false,source);
    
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
					  const bool useMixedPrec,
					  const ChronoHistoryPair& chrono)
  {
    const TmclovPhasedLinks links(conf,u1b,q.cSW);
    
    // S=chi^dagger*A(mu)^-1*chi with chi=K_+(mu_1)*phi, or phi for the plain factor, so that with
    // Z=A(mu)^-1*chi and Y=K_-(mu)*Z=K_+(mu)^-1*chi,
    // delta S=-2*Re Z^dagger*delta K_+(mu)*Y+2*Re Z^dagger*delta K_+(mu_1)*phi
    const TmclovKernel num(links,q,factor.massNum);
    std::optional<TmclovKernel> den;
    if(factor.ratio)
      den.emplace(links,q,factor.massDen);
    
    // The two terms of a ratio nearly cancel, their difference being of the order of mu_1-mu.
    // With the multigrid, Y=phi+W, with W=K_+(mu)^-1*[K_+(mu_1)-K_+(mu)]*phi solved on the
    // exact difference, so that the solver error is relative to W and not to phi, and
    // Z=K_-(mu)^-1*Y, K_- being K_+ at -mu, enters the difference of the two terms, of the same
    // order. Without it, each K_+ solve costs a solve of A, so Z=A(mu)^-1*chi is solved once
    // and Y=K_-(mu)*Z, whose error is relative to phi, needing a tighter residue
    const bool differenceSolve=
      factor.ratio and
      tmclov_multigrid_available(factor.massNum);
    
    OddField<spincolor> Z("exact factor Z",WITH_HALO);
    OddField<spincolor> Y("exact factor Y",WITH_HALO);
    if(differenceSolve)
      {
	OddField<spincolor> difference("exact factor operator difference",WITH_HALO);
	OddField<spincolor> atNum("exact factor K_+ phi",WITH_HALO);
	den->apply(difference,false,pf);
	num.apply(atNum,false,pf);
	difference-=atNum;
	
	OddField<spincolor> W("exact factor W",WITH_HALO);
	num.invert(W,residue,useMixedPrec,difference,chrono[0]);
	Y=pf;
	Y+=W;
	
	const TmclovKernel opposite(links,q,-factor.massNum);
	opposite.invert(Z,residue,useMixedPrec,Y,chrono[1]);
      }
    else
      {
	OddField<spincolor> chi("exact factor chi",WITH_HALO);
	if(factor.ratio)
	  {
	    static bool warned=false;
	    if(not warned)
	      WARNING("no multigrid for the Hasenbusch ratio at mass %lg, its force error is relative to the pseudofermion and needs a tighter residue than with the multigrid\n",factor.massNum);
	    warned=true;
	    
	    den->apply(chi,false,pf);
	  }
	else
	  chi=pf;
	
	num.invertSquare(Z,residue,useMixedPrec,chi,chrono);
	num.apply(Y,true,Z);
      }
    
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
