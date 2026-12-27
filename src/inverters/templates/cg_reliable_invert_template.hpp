#ifndef _CG_RELIABLE_INVERT_TEMPLATE_HPP
#define _CG_RELIABLE_INVERT_TEMPLATE_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <algorithm>
#include <cmath>

#include "base/bench.hpp"
#include "base/field.hpp"
#include "routines/ios.hpp"
#include "threads/threads.hpp"

namespace nissa
{
  /// Conjugate gradient iterating in single precision, with reliable updates in double
  ///
  /// The residual iterated in single precision drifts from the true one as it decreases: each
  /// time its norm drops by the factor delta below the largest one since the last update, the
  /// solution accumulated in single precision is added to the double one, and the residual is
  /// recomputed from the double operator, the search direction being kept. The squared relative
  /// residue is that of the double operator, as in cg_invert
  template <typename T,
	    typename FD,
	    typename FS>
  void cg_reliable_invert(T& sol,
			  const FD& fDouble,
			  const FS& fSingle,
			  const int niter,
			  const double residue,
			  const T& source,
			  const double delta=0.1)
  {
    /// Field of the single precision iteration
    using TS=
      decltype(source.template fundCast<float>());
    
    const double sourceNorm2=
      source.template norm2<double>();
    if(sourceNorm2==0 or not std::isfinite(sourceNorm2))
      CRASH("invalid norm: %lg",sourceNorm2);
    
    const double target=
      residue*sourceNorm2;
    
    T r("reliable cg residual");
    T s("reliable cg operator on solution");
    TS rS("reliable cg single residual");
    TS xS("reliable cg single solution");
    TS sS("reliable cg single operator on direction");
    TS pS("reliable cg single direction",WITH_HALO);
    
    sol.reset();
    r=source;
    rS=r;
    pS=rS;
    xS.reset();
    
    // Squared norm of the residual, and its largest value since the last reliable update
    double rr=sourceNorm2;
    double maxRr=rr;
    const double delta2=
      delta*delta;
    
    int iter=0;
    int nUpdates=0;
    bool converged=false;
    while(not converged and iter<niter)
      {
	iter++;
	
	fSingle(sS,pS);
	const double pAp=
	  sS.template realPartOfScalarProdWith<double>(pS);
	const float alpha=
	  static_cast<float>(rr/pAp);
	
	FOR_EACH_SITE_DEG_OF_FIELD(xS,
				   CAPTURE(alpha,
					   TO_WRITE(xS),
					   TO_WRITE(rS),
					   TO_READ(pS),
					   TO_READ(sS)),
				   site,iDeg,
				   {
				     xS(site,iDeg)+=alpha*pS(site,iDeg);
				     rS(site,iDeg)-=alpha*sS(site,iDeg);
				   });
	
	double rrNew=
	  rS.template norm2<double>();
	if(not std::isfinite(rrNew))
	  CRASH("reliable cg residue %lg at iteration %d",rrNew,iter);
	maxRr=std::max(maxRr,rrNew);
	
	// Reliable update: the solution moves to double, the residual is recomputed in double
	if(rrNew<delta2*maxRr or rrNew<target)
	  {
	    FOR_EACH_SITE_DEG_OF_FIELD(sol,
				       CAPTURE(TO_WRITE(sol),
					       TO_READ(xS)),
				       site,iDeg,
				       {
					 sol(site,iDeg)+=xS(site,iDeg);
				       });
	    xS.reset();
	    
	    fDouble(s,sol);
	    r=source;
	    r-=s;
	    rrNew=r.template norm2<double>();
	    rS=r;
	    
	    maxRr=rrNew;
	    nUpdates++;
	    converged=(rrNew<target);
	    VERBOSITY_LV3_MASTER_PRINTF("reliable update %d at iteration %d, relative residue %lg\n",nUpdates,iter,rrNew/sourceNorm2);
	  }
	
	const float beta=
	  static_cast<float>(rrNew/rr);
	rr=rrNew;
	
	FOR_EACH_SITE_DEG_OF_FIELD(pS,
				   CAPTURE(beta,
					   TO_WRITE(pS),
					   TO_READ(rS)),
				   site,iDeg,
				   {
				     auto& d=pS(site,iDeg);
				     d=rS(site,iDeg)+beta*d;
				   });
	
	if(iter%10==0)
	  VERBOSITY_LV2_MASTER_PRINTF("iter %d relative residue: %lg\n",iter,rr/sourceNorm2);
      }
    
    if(not converged)
      CRASH("reliable cg not converged after %d iterations, relative residue %lg where %lg was required",iter,rr/sourceNorm2,residue);
    
    VERBOSITY_LV1_MASTER_PRINTF(" Total reliable cg iterations: %d, %d reliable updates, final relative residue %lg where %lg was required\n",
				iter,nUpdates,rr/sourceNorm2,residue);
    solverIterations<float>+=iter;
  }
  
  /// Operator taking the shift as second argument, viewed without shift
  ///
  /// Declared at namespace scope: nvcc refuses a function-local type in the solver device lambdas
  template <typename A>
  struct UnshiftedOperator
  {
    /// Shifted operator
    const A& apply;
    
    /// Callable
    template <typename O,
	      typename I>
    void operator()(O& out,
		    const I& in) const
    {
      apply(out,0.0,in);
    }
  };
}

#endif
