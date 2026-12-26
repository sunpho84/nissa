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
  };
  
  /// List the determinant factors of all flavours, in flavour order and from the lightest
  ///
  /// HasenbuschMasses M_1<...<M_N split det(A) with the shifts s_k=M_k^2-m^2, where A>=m^2:
  /// A/(A+s_1), (A+s_1)/(A+s_2), ..., and finally A+s_N. Without masses the flavour is one plain factor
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
	
	// The shift of the lightest factor is zero, then each mass adds one
	std::vector<double> shifts(1,0.0);
	for(size_t i=0;i<masses.size();i++)
	  {
	    const double lower=
	      (i==0)?std::abs(q.mass):masses[i-1];
	    
	    if(not(masses[i]>lower))
	      CRASH("Hasenbusch masses of quark %s must increase from above |Mass|=%lg, received %lg after %lg",
		    q.name.c_str(),std::abs(q.mass),masses[i],lower);
	    
	    shifts.push_back(masses[i]*masses[i]-q.mass*q.mass);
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
			       .carriesCloverDeterminant=not ratio});
	  }
      }
    
    return factors;
  }
  
  /// List the determinant factors of the flavours of a theory
  inline std::vector<FermionFactor> fermion_factors(const theory_pars_t& theory)
  {
    return fermion_factors(theory.quarks);
  }
}

#endif
