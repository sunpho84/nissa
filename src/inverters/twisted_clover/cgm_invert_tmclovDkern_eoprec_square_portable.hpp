#ifndef _CGM_INVERT_TMCLOVDKERN_EOPREC_SQUARE_PORTABLE_HPP
#define _CGM_INVERT_TMCLOVDKERN_EOPREC_SQUARE_PORTABLE_HPP

#include <base/field.hpp>
#include <new_types/rat_approx.hpp>
#include <new_types/su3.hpp>

namespace nissa
{
  /// Solve the shifted systems of the square of the twisted-clover kernel using the selected precision path
  ///
  /// In single precision the solutions are checked, and corrected when needed, in double precision
  void inv_tmclovDkern_eoprec_square_cgm_portable_run_hm_up_to_comm_prec(std::vector<OddField<spincolor>>& solutions,
									  const EoField<quad_su3>& conf,
									  const double kappa,
									  const OddField<clover_term_t>& Cl_odd,
									  const EvnField<inv_clover_term_t>& invCl_evn,
									  const double mu,
									  const std::vector<double>& poles,
									  const int maxIterations,
									  const double residue,
									  const OddField<spincolor>& source,
									  const bool useSinglePrec=false);
  
  /// Apply the rational function of the square of the twisted-clover kernel to the source
  inline void summ_src_and_all_inv_tmclovDkern_eoprec_square_cgm_portable(OddField<spincolor>& chi,
									  const EoField<quad_su3>& conf,
									  const double kappa,
									  const OddField<clover_term_t>& Cl_odd,
									  const EvnField<inv_clover_term_t>& invCl_evn,
									  const double mu,
									  const rat_approx_t& appr,
									  const int& niter_max,
									  const double& req_res,
									  const OddField<spincolor>& source)
  {
    std::vector<OddField<spincolor>> temp(appr.degree(),{"temp",WITH_HALO});
    
    inv_tmclovDkern_eoprec_square_cgm_portable_run_hm_up_to_comm_prec(temp,conf,kappa,Cl_odd,invCl_evn,mu,appr.poles,niter_max,req_res,source);
    
    chi=source;
    chi*=appr.cons;
    
    for(int iterm=0;iterm<appr.degree();iterm++)
      FOR_EACH_SITE_DEG_OF_FIELD(chi,
				 CAPTURE(TO_WRITE(chi),
					 w=appr.weights[iterm],
					 t=temp[iterm].getReadable()),
				 site,iDeg,
				 {
				   chi(site,iDeg)+=
				     w*t(site,iDeg);
				 });
  }
}

#endif
