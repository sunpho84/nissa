#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include "dirac_operators/tmclovD_eoprec/dirac_operator_tmclovD_eoprec.hpp"
#include "inverters/templates/cgm_invert_template_threaded.hpp"

#include "cgm_invert_tmclovDkern_eoprec_square_portable.hpp"

namespace nissa
{
  void inv_tmclovDkern_eoprec_square_cgm_portable_run_hm_up_to_comm_prec(std::vector<OddField<spincolor>>& solutions,
									  const EoField<quad_su3>& conf,
									  const double kappa,
									  const OddField<clover_term_t>& Cl_odd,
									  const EvnField<inv_clover_term_t>& invCl_evn,
									  const double mu,
									  const std::vector<double>& poles,
									  const int maxIterations,
									  const double residue,
									  const OddField<spincolor>& source)
  {
    if(not poles.empty())
      {
	OddField<spincolor> temp1("temp1",WITH_HALO);
	EvnField<spincolor> temp2("temp2",WITH_HALO);
	const ApplyTmclovDkernSquareFunctor apply(conf,kappa,Cl_odd,invCl_evn,mu,temp1,temp2);
	cgm_invert(solutions,poles,apply,maxIterations,std::vector<double>(poles.size(),residue),source);
      }
  }
}
