#ifdef HAVE_CONFIG_H
 #include "config.hpp"
#endif

#include <optional>

#include "base/bench.hpp"
#include "base/vectors.hpp"
#include "communicate/borders.hpp"
#include "communicate/edges.hpp"
#include "dirac_operators/tmD_eoprec/dirac_operator_tmD_eoprec_portable.hpp"
#include "dirac_operators/tmclovD_eoprec/dirac_operator_tmclovD_eoprec.hpp"
#include "hmc/fermions/roottm_clov_eoimpr_quark_force.hpp"
#include "hmc/fermions/tmclov_kernel.hpp"
#include "hmc/gauge/clover_det_force.hpp"
#include "new_types/su3_op.hpp"
#include "threads/threads.hpp"

namespace nissa
{
  void summ_tmclov_kernel_derivative(EoField<quad_su3>& F,
                                     std::optional<EoField<clover_term_t>>& cloverGradient,
                                     const EoField<quad_su3>& conf,
                                     const EoField<quad_u1>& u1b,
                                     const EvnField<inv_clover_term_t>& inverse,
                                     const OddField<spincolor>& Xodd,
                                     const OddField<spincolor>& Yodd,
                                     const double weight)
  {
    EoField<spincolor> X("force X",WITH_HALO),Y("force Y",WITH_HALO);
    EvnField<spincolor> temporary("force even temporary",WITH_HALO);
    const AnisDopPars isotropic{};
    X.oddPart=Xodd;
    Y.oddPart=Yodd;
    
    // The hopping helper supplies -2D_eo, hence the factor 1/2 in both reconstructions
    // X_e=-B_e,-^-1*D_eo*X_o, Y_e=-B_e,+^-1*D_eo*Y_o
    tmn2Deo_or_tmn2Doe_eos(temporary,conf,isotropic,X.oddPart);
    inv_tmclovDee_or_oo_eos(X.evenPart,inverse,true,temporary);
    X.evenPart*=0.5;
    tmn2Deo_or_tmn2Doe_eos(temporary,conf,isotropic,Y.oddPart);
    inv_tmclovDee_or_oo_eos(Y.evenPart,inverse,false,temporary);
    Y.evenPart*=0.5;
    X.updateHalo();
    Y.updateHalo();
    
    if(cloverGradient)
      add_clover_pseudofermion_gradient(*cloverGradient,X,Y,weight);
    
    // W=zV contributes a fixed scalar phase z: dS/dV is accumulated with it
    for(int eo=0;eo<2;eo++)
      {
        PAR(0,
            locVolh,
            CAPTURE(eo,
                    weight,
                    TO_READ(X),
                    TO_READ(Y),
                    TO_READ(u1b),
                    TO_WRITE(F)),
            x,
            {
              for(int mu=0;mu<NDIM;mu++)
                {
                  const int next=loceo_neighup[eo][x][mu];
                  su3 contribution;
                  su3_put_to_zero(contribution);
                  // Both conjugate terms in delta S pair the neighbouring X/Y with the local Y/X
                  for(int i=0;i<2;i++)
                    {
                      spincolor a,projected;
                      spincolor_copy(a,(i==0?X[!eo][next]:Y[!eo][next]));
                      const auto& b=(i==0?Y[eo][x]:X[eo][x]);
                      spincolor_copy(projected,a);
                      dirac_subt_the_prod_spincolor(projected,base_gamma[iGammaOfMu(mu)],a);
                      safe_dirac_prod_spincolor(projected,base_gamma[5],projected);
                      for(int row=0;row<NCOL;row++)
                        for(int col=0;col<NCOL;col++)
                          for(int spin=0;spin<NDIRAC;spin++)
                            complex_summ_the_conj2_prod(contribution[row][col],projected[spin][row],b[spin][col]);
                    }
                  
                  // dS=Re Tr(F delta V); link multiplication and TA are deferred to the caller
                  complex phasedWeight;
                  complex_prod_double(phasedWeight,u1b[eo][x][mu],weight);
                  su3_summ_the_prod_complex(F[eo][x][mu],contribution,phasedWeight);
                }
            });
      }
  }
  
  void summ_the_roottm_clov_eoimpr_quark_force(EoField<quad_su3>& F,
                                             EoField<quad_su3>& conf,
                                             const OddField<spincolor>& pf,
                                             const EoField<quad_u1>& u1b,
                                             const rat_approx_t& appr,
                                             const quark_content_t& q,
                                             const double residue,
                                             const bool addDeterminant,
                                             const bool useMixedPrec)
  {
    const int nterms=
      appr.degree();
    
    START_TIMING(quark_force_over_time,nquark_force_over);
    {
      const TmclovPhasedLinks links(conf,u1b,q.cSW);
      const TmclovKernel kernel(links,q,q.mass);
      std::vector<OddField<spincolor>> chi(nterms,{"chi",WITH_HALO});
      STOP_TIMING(quark_force_over_time);
      
      // Solve all the shifted systems
      kernel.invertShiftedSquares(chi,appr.poles,residue,useMixedPrec,pf);
      UNPAUSE_TIMING(quark_force_over_time);
      
      std::optional<EoField<clover_term_t>> cloverGradient;
      if(q.cSW!=0)
	{
	  cloverGradient.emplace("force clover gradient");
	  cloverGradient->reset();
	  
	  // The even-block determinant is a fixed part of the flavour action, not of the expansion
	  if(addDeterminant)
	    add_clover_determinant_gradient(*cloverGradient,kernel.inverse,q.deg/2.0);
	}
      
      // Sum the derivative of each term of the expansion
      for(int iterm=0;iterm<nterms;iterm++)
	{
	  // Appendix B, Eqs. B.8-B.11 of https://arxiv.org/abs/0905.3331
	  // X_o=(A+pole)^-1*phi and Y_o=K_-*X_o give delta S=-2*weight*Re X^dagger*delta Q_+*Y
	  OddField<spincolor> Yodd("force Y odd",WITH_HALO);
	  kernel.apply(Yodd,true,chi[iterm]);
	  summ_tmclov_kernel_derivative(F,cloverGradient,conf,u1b,kernel.inverse,chi[iterm],Yodd,appr.weights[iterm]);
	}
      
      // The clover loops use the phased links
      if(cloverGradient)
	add_clover_gradient_force(F,conf,u1b,*cloverGradient,q.cSW);
    }
    
    STOP_TIMING(quark_force_over_time);
  }
}
