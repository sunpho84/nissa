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
#include "operations/su3_paths/clover_term.hpp"
#include "inverters/twisted_clover/cg_64_invert_tmclovD_eoprec.hpp"
#include "new_types/su3_op.hpp"
#include "threads/threads.hpp"

namespace nissa
{
  /// Derivative of xQy
  CUDA_HOST_AND_DEVICE void get_point_twisted_force(su3 out,eo_ptr<spincolor> a,eo_ptr<spincolor> b,int eo,int ieo,int dir)
  {
    int ineoup=loceo_neighup[eo][ieo][dir];
    
    spincolor temp;
    spincolor_copy(temp,a[!eo][ineoup]);
    dirac_subt_the_prod_spincolor(temp,base_gamma[iGammaOfMu(dir)],a[!eo][ineoup]);
    safe_dirac_prod_spincolor(temp,base_gamma[5],temp);
    
    for(int ic1=0;ic1<NCOL;ic1++)
      for(int ic2=0;ic2<NCOL;ic2++)
	{
	  complex& o=out[ic1][ic2];
	  complex_put_to_zero(o);
	  
	  for(int id=0;id<NDIRAC;id++)
	    complex_subt_the_conj2_prod(o,temp[id][ic1],b[eo][ieo][id][ic2]);
	}
  }
  
  // Compute the insertion to be plugged inside the clover staples
  void compute_clover_staples_insertions(eo_ptr<as2t_su3> cl_insertion,eo_ptr<spincolor> X,eo_ptr<spincolor> Y)
  {
    CRASH("reimplement");
    // for(int eo=0;eo<2;eo++)
    //   {
    // 	NISSA_PARALLEL_LOOP(jeo,0,locVolh)
    // 	  {
    // 	    for(int mu=0;mu<NDIM;mu++)
    // 	      for(int nu=mu+1;nu<NDIM;nu++)
    // 		{
    // 		  int ipair=edge_numb[mu][nu];
    // 		  const dirac_matr m=dirac_prod(base_gamma[5],dirac_prod(base_gamma[igamma_of_mu[mu]],base_gamma[igamma_of_mu[nu]]));
		  
    // 		  su3& ins=cl_insertion[eo][jeo][ipair];
    // 		  spincolor tempX,tempY;
    // 		  unsafe_dirac_prod_spincolor(tempX,m,X[eo][jeo]);
    // 		  unsafe_dirac_prod_spincolor(tempY,m,Y[eo][jeo]);
		  
    // 		  su3_put_to_zero(ins);
		  
    // 		  for(int ic1=0;ic1<NCOL;ic1++)
    // 		    for(int ic2=0;ic2<NCOL;ic2++)
    // 		      for(int id=0;id<NDIRAC;id++)
    // 			{
    // 			  complex_summ_the_conj2_prod(ins[ic1][ic2],tempY[id][ic1],X[eo][jeo][id][ic2]);
    // 			  complex_summ_the_conj2_prod(ins[ic1][ic2],tempX[id][ic1],Y[eo][jeo][id][ic2]);
    // 			}
    // 		}
    // 	  }
    // 	NISSA_PARALLEL_LOOP_END;
    // 	set_borders_invalid(cl_insertion[eo]);
    //   }
  }
  
  // Compute the clover staples
  CUDA_HOST_AND_DEVICE void get_clover_staples(su3 stap,eo_ptr<quad_su3> conf,int eo,int ieo,int dir,eo_ptr<as2t_su3> cl_insertion,double cSW)
  {
    su3_put_to_zero(stap);
    
    for(int inu=0;inu<NDIM-1;inu++)
      {
	int nu=perpDirs[dir][inu];
	
	int xpmu=loceo_neighup[eo][ieo][dir];
	int xmnu=loceo_neighdw[eo][ieo][nu];
	int xpnu=loceo_neighup[eo][ieo][nu];
	int xpmumnu=loceo_neighdw[!eo][xpmu][nu];
	int xpmupnu=loceo_neighup[!eo][xpmu][nu];
	
	int ipair=edge_numb[dir][nu];
	
	for(int i=0;i<4;i++)
	  {
	    double sign;
	    if(dir<nu) sign=+1.0;
	    else       sign=-1.0;
	    
	    su3 u;
	    
	    su3_put_to_diag_double(u,sign);
	    if(i==0) safe_su3_prod_su3(u,u,cl_insertion[!eo][xpmu][ipair]);
	    safe_su3_prod_su3(u,u,conf[!eo][xpmu][nu]);
	    if(i==1) safe_su3_prod_su3(u,u,cl_insertion[eo][xpmupnu][ipair]);
	    safe_su3_prod_su3_dag(u,u,conf[!eo][xpnu][dir]);
	    if(i==2) safe_su3_prod_su3(u,u,cl_insertion[!eo][xpnu][ipair]);
	    safe_su3_prod_su3_dag(u,u,conf[eo][ieo][nu]);
	    if(i==3) safe_su3_prod_su3(u,u,cl_insertion[eo][ieo][ipair]);
	    su3_summassign(stap,u);
	    
	    su3 v;
	    
	    su3_put_to_diag_double(v,sign);
	    if(i==0) safe_su3_prod_su3(v,v,cl_insertion[!eo][xpmu][ipair]);
	    safe_su3_prod_su3_dag(v,v,conf[eo][xpmumnu][nu]);
	    if(i==1) safe_su3_prod_su3(v,v,cl_insertion[eo][xpmumnu][ipair]);
	    safe_su3_prod_su3_dag(v,v,conf[!eo][xmnu][dir]);
	    if(i==2) safe_su3_prod_su3(v,v,cl_insertion[!eo][xmnu][ipair]);
	    safe_su3_prod_su3(v,v,conf[!eo][xmnu][nu]);
	    if(i==3) safe_su3_prod_su3(v,v,cl_insertion[eo][ieo][ipair]);
	    su3_subtassign(stap,v);
	  }
      }
  }
  
  void summ_the_roottm_clov_eoimpr_quark_force(EoField<quad_su3>& F,
                                             EoField<quad_su3>& conf,
                                             const OddField<spincolor>& pf,
                                             const EoField<quad_u1>& u1b,
                                             const rat_approx_t& appr,
                                             const quark_content_t& q,
                                             const double residue)
  {
    if(q.cSW!=0)
      CRASH("Twisted-clover force: clover derivatives are not restored yet");
    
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
