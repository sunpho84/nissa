#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include "dirac_operators/tmclovD_eoprec/dirac_operator_tmclovD_eoprec.hpp"
#include "hmc/backfield.hpp"
#include "hmc/fermions/tmclov_kernel.hpp"
#include "inverters/twisted_clover/cg_invert_tmclovD_eoprec.hpp"
#include "inverters/twisted_clover/cgm_invert_tmclovDkern_eoprec_square.hpp"
#include "operations/su3_paths/clover_term.hpp"

namespace nissa
{
  namespace
  {
    /// Iterations allowed to the CG solves
    constexpr int maxIterations=10000000;
  }
  
  TmclovPhasedLinks::TmclovPhasedLinks(EoField<quad_su3>& conf,
				       const EoField<quad_u1>& phases,
				       const double cSW) :
    conf(conf),
    phases(phases),
    unphased("twisted clover unphased links"),
    clover("twisted clover term")
  {
    unphased=conf;
    add_backfield_without_stagphases_to_conf(conf,phases);
    clover_term(clover,cSW,conf);
  }
  
  TmclovPhasedLinks::~TmclovPhasedLinks()
  {
    conf=unphased;
  }
  
  TmclovKernel::TmclovKernel(const TmclovPhasedLinks& links,
			     const quark_content_t& q,
			     const double mass) :
    links(links),
    kappa(q.kappa),
    cSW(q.cSW),
    mass(mass),
    inverse("twisted clover even inverse")
  {
    invert_twisted_clover_term(inverse,mass,kappa,links.clover.evenPart);
  }
  
  void TmclovKernel::apply(OddField<spincolor>& out,
			   const bool dag,
			   const OddField<spincolor>& in) const
  {
    EvnField<spincolor> temporary("twisted clover even temporary",WITH_HALO);
    tmclovDkern_eoprec_eos(out,temporary,links.conf,kappa,AnisDopPars{},links.clover.oddPart,inverse,dag,mass,in);
  }
  
  void TmclovKernel::applySquare(OddField<spincolor>& out,
				 const OddField<spincolor>& in) const
  {
    OddField<spincolor> temporary("twisted clover odd temporary",WITH_HALO);
    EvnField<spincolor> evenTemporary("twisted clover even temporary",WITH_HALO);
    tmclovDkern_eoprec_square_eos(out,temporary,evenTemporary,links.conf,kappa,AnisDopPars{},links.clover.oddPart,inverse,mass,in);
  }
  
  void TmclovKernel::invertShiftedSquares(std::vector<OddField<spincolor>>& out,
					  const std::vector<double>& poles,
					  const double residue,
					  const bool useMixedPrec,
					  const OddField<spincolor>& in,
					  const ChronoHistoryPair& chrono) const
  {
    const int nPoles=
      poles.size();
    
    int iUnshifted=-1;
    for(int iPole=0;iPole<nPoles;iPole++)
      if(poles[iPole]==0)
	iUnshifted=iPole;
    
    const bool unshiftedSolved=
      iUnshifted>=0 and
      inv_tmclovDkern_eoprec_square_with_multigrid(out[iUnshifted],links.conf,kappa,cSW,mass,residue,in,chrono);
    
    if(not unshiftedSolved)
      inv_tmclovDkern_eoprec_square_cgm_run_hm_up_to_comm_prec(out,links.conf,kappa,links.clover.oddPart,inverse,mass,poles,maxIterations,residue,in,useMixedPrec);
    else
      if(nPoles>1)
	{
	  // Only the remaining poles, in a separate set of solutions
	  std::vector<double> shiftedPoles;
	  std::vector<OddField<spincolor>> shiftedOut;
	  for(int iPole=0;iPole<nPoles;iPole++)
	    if(iPole!=iUnshifted)
	      {
		shiftedPoles.push_back(poles[iPole]);
		shiftedOut.emplace_back("shifted solution",WITH_HALO);
	      }
	  
	  inv_tmclovDkern_eoprec_square_cgm_run_hm_up_to_comm_prec(shiftedOut,links.conf,kappa,links.clover.oddPart,inverse,mass,shiftedPoles,maxIterations,residue,in,useMixedPrec);
	  
	  for(int iPole=0,iShifted=0;iPole<nPoles;iPole++)
	    if(iPole!=iUnshifted)
	      out[iPole]=shiftedOut[iShifted++];
	}
  }
  
  void TmclovKernel::invertSquare(OddField<spincolor>& out,
				  const double residue,
				  const bool useMixedPrec,
				  const OddField<spincolor>& in,
				  const ChronoHistoryPair& chrono) const
  {
    std::vector<OddField<spincolor>> solution(1,{"square solution",WITH_HALO});
    invertShiftedSquares(solution,{0.0},residue,useMixedPrec,in,chrono);
    out=solution[0];
  }
  
  void TmclovKernel::invert(OddField<spincolor>& out,
			    const double residue,
			    const bool useMixedPrec,
			    const OddField<spincolor>& in,
			    const ChronoHistory& chrono) const
  {
    if(not inv_tmclovDkern_eoprec_with_multigrid(out,links.conf,kappa,cSW,mass,residue,in,chrono))
      {
	OddField<spincolor> squareSolution("square solution",WITH_HALO);
	invertSquare(squareSolution,residue,useMixedPrec,in);
	apply(out,true,squareSolution);
      }
  }
  
  void TmclovKernel::applyRational(OddField<spincolor>& out,
				   const rat_approx_t& rat,
				   const double residue,
				   const OddField<spincolor>& in) const
  {
    summ_src_and_all_inv_tmclovDkern_eoprec_square_cgm(out,links.conf,kappa,links.clover.oddPart,inverse,mass,rat,maxIterations,residue,in);
  }
}
