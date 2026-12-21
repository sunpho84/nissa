#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include "hmc/gauge/clover_det_force.hpp"

#include "geometry/geometry_eo.hpp"
#include "hmc/backfield.hpp"
#include "new_types/su3_op.hpp"
#include "operations/su3_paths/clover_term.hpp"
#include "threads/threads.hpp"

namespace nissa
{
  namespace
  {
    /// Add scale*x*conj(y) to one colour-matrix entry
    template <typename G,
              typename X,
              typename Y>
    CUDA_HOST_AND_DEVICE void add_outer(G&& g,
                                        const int row,
                                        const int col,
                                        const X& x,
                                        const Y& y,
                                        const double scale)
    {
      g[row][col][RE]+=scale*(x[RE]*y[RE]+x[IM]*y[IM]);
      g[row][col][IM]+=scale*(x[IM]*y[RE]-x[RE]*y[IM]);
    }
    
    /// Entry of the gradient with respect to the leaf sum P of one plaquette orientation
    ///
    /// Adjoint of the chromo decomposition, with P ordered by edge_numb: 01,02,03,12,13,23
    /// C0=i(P3-P2), C1=P1+P4+i(P5-P0), C2=i(P3+P2), C3=P4-P1+i(P5+P0)
    template <typename G>
    CUDA_HOST_AND_DEVICE void chromo_adjoint_entry(complex out,
                                                   const G& g,
                                                   const int pair,
                                                   const int row,
                                                   const int col)
    {
      const auto& c0=g[0][row][col];
      const auto& c1=g[1][row][col];
      const auto& c2=g[2][row][col];
      const auto& c3=g[3][row][col];
      switch(pair)
        {
        case 0:
          out[RE]=-c1[IM]+c3[IM];
          out[IM]=c1[RE]-c3[RE];
          break;
        case 1:
          out[RE]=c1[RE]-c3[RE];
          out[IM]=c1[IM]-c3[IM];
          break;
        case 2:
          out[RE]=-c0[IM]+c2[IM];
          out[IM]=c0[RE]-c2[RE];
          break;
        case 3:
          out[RE]=c0[IM]+c2[IM];
          out[IM]=-c0[RE]-c2[RE];
          break;
        case 4:
          out[RE]=c1[RE]+c3[RE];
          out[IM]=c1[IM]+c3[IM];
          break;
        case 5:
          out[RE]=c1[IM]+c3[IM];
          out[IM]=-c1[RE]-c3[RE];
          break;
        }
    }
    
    /// Convert the gradient with respect to the clover components into the leaf insertions
    ///
    /// The clover factor -cSW/4 and the leaf projection P=(L-L^dagger)/4 are both included,
    /// hence G_L=-cSW*(G_P-G_P^dagger)/16
    template <typename G,
              typename I>
    CUDA_HOST_AND_DEVICE void clover_to_leaf_insertion(I&& insertion,
                                                       const G& g,
                                                       const double cSW)
    {
      const double scale=-cSW/16;
      for(int pair=0;pair<6;pair++)
        for(int row=0;row<NCOL;row++)
          for(int col=0;col<NCOL;col++)
            {
              complex direct,transposed;
              chromo_adjoint_entry(direct,g,pair,row,col);
              chromo_adjoint_entry(transposed,g,pair,col,row);
              insertion[pair][row][col][RE]=scale*(direct[RE]-transposed[RE]);
              insertion[pair][row][col][IM]=scale*(direct[IM]+transposed[IM]);
            }
    }
    
    /// Gather the four cyclic clover leaves for each plaquette touching this link
    ///
    ///       b+c <---- b+a+c
    ///        |          ^
    ///        v          |
    ///        b ---->  b+a
    ///
    /// Edges 0,1,2,3 follow this oriented loop; each corner starts a cyclic leaf
    template <typename U,
              typename I>
    CUDA_HOST_AND_DEVICE void point_clover_loop_force(su3 force,
                                                      const U& links,
                                                      const I& insertion,
                                                      const int x,
                                                      const int dir)
    {
      su3_put_to_zero(force);
      for(int other=0;other<NDIM;other++)
        if(other!=dir)
          {
            const int a=(dir<other)?dir:other;
            const int b=(dir<other)?other:dir;
            const int pair=edge_numb[a][b];
            for(int side=0;side<2;side++)
              {
                const int base=
                  (side==0)?x:loclxNeighdw[x][other];
                const int target=
                  (dir==a)?((side==0)?0:2):((side==0)?3:1);
                const int corners[4]={base,
                                      loclxNeighup[base][a],
                                      loclxNeighup[loclxNeighup[base][a]][b],
                                      loclxNeighup[base][b]};
                su3 edges[4];
                su3_copy(edges[0],links[base][a]);
                su3_copy(edges[1],links[corners[1]][b]);
                unsafe_su3_hermitian(edges[2],links[corners[3]][a]);
                unsafe_su3_hermitian(edges[3],links[base][b]);
                for(int corner=0;corner<4;corner++)
                  {
                    const int position=(target-corner+4)%4;
                    su3 before,after;
                    su3_put_to_diag_double(before,1);
                    su3_put_to_diag_double(after,1);
                    for(int i=0;i<position;i++)
                      safe_su3_prod_su3(before,before,edges[(corner+i)%4]);
                    for(int i=position+1;i<4;i++)
                      safe_su3_prod_su3(after,after,edges[(corner+i)%4]);
                    
                    // Edges 0,1 run along the link: after*G^dagger*before; edges 2,3 against it: before^dagger*G*after^dagger
                    const auto& gradient=insertion[corners[corner]][pair];
                    su3 temporary,contribution;
                    if(target<2)
                      {
                        unsafe_su3_prod_su3_dag(temporary,after,gradient);
                        unsafe_su3_prod_su3(contribution,temporary,before);
                      }
                    else
                      {
                        unsafe_su3_dag_prod_su3(temporary,before,gradient);
                        unsafe_su3_prod_su3_dag(contribution,temporary,after);
                      }
                    su3_summassign(force,contribution);
                  }
              }
          }
    }
    
    /// Add the force of the clover loops carrying the given leaf insertions, multiplied by the phases
    void add_clover_loop_force(EoField<quad_su3>& force,
                               const EoField<quad_su3>& conf,
                               const EoField<quad_u1>& phase,
                               const LxField<as2t_su3>& insertion)
    {
      LxField<quad_su3> links("clover force links",WITH_HALO_EDGES);
      paste_eo_parts_into_lx_vector(links,conf);
      links.updateEdges();
      insertion.updateEdges();
      
      LxField<quad_su3> lxForce("clover loop force");
      PAR(0,
          locVol,
          CAPTURE(TO_READ(links),
                  TO_READ(insertion),
                  TO_WRITE(lxForce)),
          x,
          {
            for(int dir=0;dir<NDIM;dir++)
              point_clover_loop_force(lxForce[x][dir],links,insertion,x,dir);
          });
      
      EoField<quad_su3> eoForce("clover loop force eo");
      split_lx_vector_into_eo_parts(eoForce,lxForce);
      for(int parity=0;parity<2;parity++)
        PAR(0,
            locVolh,
            CAPTURE(parity,
                    TO_WRITE(force),
                    TO_READ(eoForce),
                    TO_READ(phase)),
            site,
            {
              for(int dir=0;dir<NDIM;dir++)
                su3_summ_the_prod_complex(force[parity][site][dir],eoForce[parity][site][dir],phase[parity][site][dir]);
            });
    }
  }
  
  void add_clover_pseudofermion_force(EoField<quad_su3>& force,
                                      const EoField<quad_su3>& phasedConf,
                                      const EoField<quad_u1>& phase,
                                      const double cSW,
                                      const EoField<spincolor>& X,
                                      const EoField<spincolor>& Y)
  {
    LxField<as2t_su3> insertion("clover pseudofermion insertion",WITH_HALO_EDGES);
    for(int parity=0;parity<2;parity++)
      PAR(0,
          locVolh,
          CAPTURE(parity,
                  cSW,
                  TO_READ(X),
                  TO_READ(Y),
                  TO_WRITE(insertion)),
          site,
          {
            const auto& x=X[parity][site];
            const auto& y=Y[parity][site];
            clover_term_t gradient;
            for(int component=0;component<4;component++)
              su3_put_to_zero(gradient[component]);
            
            // Spins 2*chirality and 2*chirality+1 form the chiral block of components 2*chirality, 2*chirality+1
            for(int row=0;row<NCOL;row++)
              for(int col=0;col<NCOL;col++)
                for(int chirality=0;chirality<2;chirality++)
                  {
                    const int spin=2*chirality;
                    const double scale=(chirality==0)?-2:2;
                    add_outer(gradient[2*chirality],row,col,x[spin][row],y[spin][col],scale);
                    add_outer(gradient[2*chirality],row,col,x[spin+1][row],y[spin+1][col],-scale);
                    add_outer(gradient[2*chirality+1],row,col,x[spin+1][row],y[spin][col],scale);
                    add_outer(gradient[2*chirality+1],row,col,y[spin+1][row],x[spin][col],scale);
                  }
            clover_to_leaf_insertion(insertion[loclx_of_loceo[parity][site]],gradient,cSW);
          });
    
    add_clover_loop_force(force,phasedConf,phase,insertion);
  }
  
  void add_clover_determinant_force(EoField<quad_su3>& force,
                                    EoField<quad_su3>& conf,
                                    const EoField<quad_u1>& phase,
                                    const quark_content_t& q)
  {
    if(q.cSW!=0)
      {
        if(q.deg!=2)
          CRASH("Clover determinant force currently supports a degenerate pair");
        
        add_backfield_without_stagphases_to_conf(conf,phase);
        EoField<clover_term_t> clover("determinant force clover");
        clover_term(clover,q.cSW,conf);
        EvnField<inv_clover_term_t> inverse("determinant force even inverse");
        invert_twisted_clover_term(inverse,q.mass,q.kappa,clover.evenPart);
        
        // The pair action -2*log|det T| varies by -2*Re Tr(T^-1*delta T): contract the inverse with the spin structure of each component
        LxField<as2t_su3> insertion("clover determinant insertion",WITH_HALO_EDGES);
        insertion.reset();
        PAR(0,
            locVolh,
            CAPTURE(cSW=q.cSW,
                    TO_READ(inverse),
                    TO_WRITE(insertion)),
            site,
            {
              clover_term_t gradient;
              for(int component=0;component<4;component++)
                su3_put_to_zero(gradient[component]);
              
              for(int row=0;row<NCOL;row++)
                for(int col=0;col<NCOL;col++)
                  for(int chirality=0;chirality<2;chirality++)
                    {
                      const auto& block=inverse[site][chirality];
                      const int diag=2*chirality;
                      const int off=diag+1;
                      for(int spin=0;spin<2;spin++)
                        {
                          const double sign=(spin==0)?-2:2;
                          gradient[diag][row][col][RE]+=sign*block[spin][col][spin][row][RE];
                          gradient[diag][row][col][IM]-=sign*block[spin][col][spin][row][IM];
                        }
                      const auto& lower=block[0][col][1][row];
                      const auto& upper=block[1][row][0][col];
                      gradient[off][row][col][RE]-=2*(lower[RE]+upper[RE]);
                      gradient[off][row][col][IM]-=2*(-lower[IM]+upper[IM]);
                    }
              clover_to_leaf_insertion(insertion[loclx_of_loceo[EVN][site]],gradient,cSW);
            });
        
        add_clover_loop_force(force,conf,phase,insertion);
        rem_backfield_without_stagphases_from_conf(conf,phase);
      }
  }
}
