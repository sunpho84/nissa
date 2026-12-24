#ifndef _CGM_INVERT_TMCLOVDKERN_EOPREC_SQUARE_HPP
#define _CGM_INVERT_TMCLOVDKERN_EOPREC_SQUARE_HPP

#include "cgm_invert_tmclovDkern_eoprec_square_portable.hpp"

namespace nissa
{
  /// Apply the rational function of the square of the twisted-clover kernel to the source
  inline void summ_src_and_all_inv_tmclovDkern_eoprec_square_cgm(OddField<spincolor>& chi,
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
    summ_src_and_all_inv_tmclovDkern_eoprec_square_cgm_portable(chi,conf,kappa,Cl_odd,invCl_evn,mu,appr,niter_max,req_res,source);
  }
  
  /// Dispatch the shifted twisted-clover solves
  inline void inv_tmclovDkern_eoprec_square_cgm_run_hm_up_to_comm_prec(std::vector<OddField<spincolor>>& solutions,
								       const EoField<quad_su3>& conf,
								       const double kappa,
								       const OddField<clover_term_t>& Cl_odd,
								       const EvnField<inv_clover_term_t>& invCl_evn,
								       const double mu,
								       const std::vector<double>& poles,
								       const int maxIterations,
								       const double residue,
								       const OddField<spincolor>& source,
								       const bool useSinglePrec=false)
  {
    inv_tmclovDkern_eoprec_square_cgm_portable_run_hm_up_to_comm_prec(solutions,conf,kappa,Cl_odd,invCl_evn,mu,poles,maxIterations,residue,source,useSinglePrec);
  }
}

#endif
