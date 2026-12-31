#ifndef _FERMION_FACTORS_HPP
#define _FERMION_FACTORS_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <cmath>
#include <vector>

#include "base/debug.hpp"
#include "hmc/theory_pars.hpp"

namespace nissa
{
  /// One factor of the determinant of a flavour, written in the even-odd operator A
  ///
  /// A ratio stands for det[(A+shiftNum)/(A+shiftDen)]^(deg/root), a plain factor for
  /// det(A+shiftNum)^(deg/root). The factors of a flavour multiply to det(A)^(deg/root)
  ///
  /// A twisted factor instead changes the twisted mass of the Schur operator, A(mu)=K_+(mu)*K_-(mu):
  /// a ratio stands for det[A(massNum)/A(massDen)], a plain factor for det A(massNum), with
  /// both shifts zero
  struct FermionFactor
  {
    /// Flavour the factor belongs to
    int flavour;
    
    /// Shift of the numerator operator
    double shiftNum;
    
    /// Shift of the denominator operator, used only by ratios
    double shiftDen;
    
    /// Whether the factor is a ratio
    bool ratio;
    
    /// Integrator timescale, zero being the outermost
    int level;
    
    /// Whether the factor carries the even-even clover determinant of its flavour
    bool carriesCloverDeterminant;
    
    /// Whether the factor changes the twisted mass instead of shifting the operator
    bool twisted;
    
    /// Twisted mass of the numerator operator
    double massNum;
    
    /// Twisted mass of the denominator operator, used only by ratios
    double massDen;
  };
  
  /// List the determinant factors of all flavours, in flavour order and from the lightest
  ///
  /// HasenbuschMasses M_1<...<M_N split det(A) with the shifts s_k=M_k^2-m^2, where A>=m^2:
  /// A/(A+s_1), (A+s_1)/(A+s_2), ..., and finally A+s_N. Without masses the flavour is one plain factor
  ///
  /// With TwistedMassHasenbusch the masses, with the sign of Mass, are twisted masses instead:
  /// A(m)/A(M_1), A(M_1)/A(M_2), ..., and finally A(M_N)
  inline std::vector<FermionFactor> fermion_factors(const std::vector<quark_content_t>& quarks)
  {
    std::vector<FermionFactor> factors;
    for(int flavour=0;flavour<(int)quarks.size();flavour++)
      {
	const quark_content_t& q=quarks[flavour];
	const std::vector<double>& masses=q.hasenbusch_masses;
	const int nFactors=masses.size()+1;
	
	if(not q.timescales.empty() and (int)q.timescales.size()!=nFactors)
	  CRASH("Quark %s has %d determinant factors but %zu timescales",q.name.c_str(),nFactors,q.timescales.size());
	
	if(not masses.empty() and q.discretiz!=ferm_discretiz::ROOT_STAG and q.discretiz!=ferm_discretiz::ROOT_TM_CLOV)
	  CRASH("Hasenbusch factors are implemented only for RootStag and RootTMClov");
	
	const bool twisted=
	  q.twisted_hasenbusch;
	if(twisted and (q.discretiz!=ferm_discretiz::ROOT_TM_CLOV or q.deg!=2))
	  CRASH("Twisted-mass Hasenbusch factors of quark %s need RootTMClov with degeneracy 2",q.name.c_str());
	
	// The shift of the lightest factor is zero, then each mass adds one; twisted factors
	// take the masses themselves
	std::vector<double> shifts(1,0.0);
	std::vector<double> twistedMasses(1,q.mass);
	for(size_t i=0;i<masses.size();i++)
	  {
	    const double lower=
	      (i==0)?std::abs(q.mass):masses[i-1];
	    
	    if(not(masses[i]>lower))
	      CRASH("Hasenbusch masses of quark %s must increase from above |Mass|=%lg, received %lg after %lg",
		    q.name.c_str(),std::abs(q.mass),masses[i],lower);
	    
	    shifts.push_back(twisted?0.0:masses[i]*masses[i]-q.mass*q.mass);
	    twistedMasses.push_back(std::copysign(masses[i],q.mass));
	  }
	
	for(int i=0;i<nFactors;i++)
	  {
	    const bool ratio=
	      (i+1<nFactors);
	    
	    factors.push_back({.flavour=flavour,
			       .shiftNum=shifts[i],
			       .shiftDen=ratio?shifts[i+1]:0.0,
			       .ratio=ratio,
			       .level=q.timescales.empty()?0:q.timescales[i],
			       .carriesCloverDeterminant=not ratio,
			       .twisted=twisted,
			       .massNum=twisted?twistedMasses[i]:q.mass,
			       .massDen=(twisted and ratio)?twistedMasses[i+1]:q.mass});
	  }
      }
    
    return factors;
  }
  
  /// List the determinant factors of the flavours of a theory
  inline std::vector<FermionFactor> fermion_factors(const theory_pars_t& theory)
  {
    return fermion_factors(theory.quarks);
  }

  /// Whether a factor of a flavour with npf pseudofermions is exact: a twisted factor, or
  /// the plain unshifted factor of an unrooted twisted-clover pair with one pseudofermion
  ///
  /// Exact factors need no rational approximation, all their solves being at single twisted masses
  inline bool is_exact_tmclov_factor(const FermionFactor& factor,
				     const quark_content_t& q,
				     const int npf)
  {
    const bool plainUnshifted=
      factor.shiftNum==0 and not factor.ratio;

    return
      q.discretiz==ferm_discretiz::ROOT_TM_CLOV and q.deg==2 and npf==1 and
      (factor.twisted or plainUnshifted);
  }
}

#endif
