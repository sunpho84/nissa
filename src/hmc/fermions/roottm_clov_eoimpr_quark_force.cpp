#ifdef HAVE_CONFIG_H
 #include "config.hpp"
#endif

#include "base/bench.hpp"
#include "base/vectors.hpp"
#include "communicate/borders.hpp"
#include "communicate/edges.hpp"
#include "dirac_operators/tmD_eoprec/dirac_operator_tmD_eoprec_portable.hpp"
#include "dirac_operators/tmclovD_eoprec/dirac_operator_tmclovD_eoprec.hpp"
#include "hmc/backfield.hpp"
#include "hmc/fermions/roottm_clov_eoimpr_quark_force.hpp"
#include "hmc/gauge/clover_det_force.hpp"
#include "operations/su3_paths/clover_term.hpp"
#include "inverters/twisted_clover/cg_64_invert_tmclovD_eoprec.hpp"
#include "new_types/su3_op.hpp"
#include "threads/threads.hpp"

namespace nissa
{
  void summ_the_roottm_clov_eoimpr_quark_force(EoField<quad_su3>& F,
                                             EoField<quad_su3>& conf,
                                             const OddField<spincolor>& pf,
                                             const EoField<quad_u1>& u1b,
                                             const rat_approx_t& appr,
                                             const quark_content_t& q,
                                             const double residue,
                                             const bool addDeterminant)
  {
    if(appr.den==0 or appr.num!=-appr.den)
      CRASH("Twisted-clover force currently supports one pseudofermion per degenerate pair");
    
    START_TIMING(quark_force_over_time,nquark_force_over);
    add_backfield_without_stagphases_to_conf(conf,u1b);
    EoField<clover_term_t> clover("force clover");
    clover_term(clover,q.cSW,conf);
    EvnField<inv_clover_term_t> inverse("force even inverse");
    invert_twisted_clover_term(inverse,q.mass,q.kappa,clover.evenPart);
    EoField<spincolor> X("force X",WITH_HALO),Y("force Y",WITH_HALO);
    EvnField<spincolor> temporary("force even temporary",WITH_HALO);
    const AnisDopPars isotropic{};
    
    // Appendix B, Eqs. B.8-B.11 of https://arxiv.org/abs/0905.3331
    // X_o=A^-1*phi and Y_o=K_-*X_o give delta S=-2 Re X^dagger*delta Q_+*Y
    STOP_TIMING(quark_force_over_time);
    inv_tmclovDkern_eoprec_square_eos_cg_64(X.oddPart,
                                          std::nullopt,
                                          conf,
                                          q.kappa,
                                          isotropic,
                                          clover.oddPart,
                                          inverse,
                                          q.mass,
                                          1000000,
                                          residue,
                                          pf);
    UNPAUSE_TIMING(quark_force_over_time);
    tmclovDkern_eoprec_eos(Y.oddPart,
                          temporary,
                          conf,
                          q.kappa,
                          isotropic,
                          clover.oddPart,
                          inverse,
                          true,
                          q.mass,
                          X.oddPart);
    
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
    
    if(q.cSW!=0)
      add_clover_force(F,conf,u1b,q.cSW,X,Y,inverse,addDeterminant);
    
    // Restore V before accumulating dS/dV: W=zV contributes a fixed scalar phase z
    rem_backfield_without_stagphases_from_conf(conf,u1b);
    for(int eo=0;eo<2;eo++)
      {
        PAR(0,
            locVolh,
            CAPTURE(eo,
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
                  su3_summ_the_prod_complex(F[eo][x][mu],contribution,u1b[eo][x][mu]);
                }
            });
      }
    
    STOP_TIMING(quark_force_over_time);
  }
}
