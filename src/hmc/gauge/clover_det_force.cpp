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
      /// Entry of the gradient with respect to the leaf sum P of one plaquette orientation
      ///
      /// Adjoint of the chromo decomposition, with P ordered by edge_numb: 01,02,03,12,13,23
      /// C0=i(P3-P2), C1=P1+P4+i(P5-P0), C2=i(P3+P2), C3=P4-P1+i(P5+P0)
      auto chromoAdjointEntry=
        [&g](complex out,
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
        };
      
      const double scale=-cSW/16;
      for(int pair=0;pair<6;pair++)
        for(int row=0;row<NCOL;row++)
          for(int col=0;col<NCOL;col++)
            {
              complex direct,transposed;
              chromoAdjointEntry(direct,pair,row,col);
              chromoAdjointEntry(transposed,pair,col,row);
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
    ///
    /// With the target edge t, the open path e1*e2*e3 (e_k the edge t+k) carries the
    /// insertion G^dagger at each of its four corners, summed in nested form:
    /// ((g1^dagger*e1+e1*g2^dagger)*e2+e1*e2*g3^dagger)*e3+e1*e2*e3*g0^dagger
    ///
    /// Edges are loaded only when needed and never stored in an array indexed at
    /// run time, which on the GPU would be placed in local memory
    ///
    /// The six contributions are accumulated locally and the output, possibly a
    /// strided site view, is written once
    template <typename F,
              typename U,
              typename I>
    CUDA_HOST_AND_DEVICE void point_clover_loop_force(F&& out,
                                                      const U& links,
                                                      const I& insertion,
                                                      const int x,
                                                      const int dir)
    {
      su3 force;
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
                const int upA=loclxNeighup[base][a];
                const int upB=loclxNeighup[base][b];
                
                auto corner=
                  [&](const int k)
                  {
                    const int i=(target+k)%4;
                    
                    return (i==0)?base:((i==1)?upA:((i==2)?loclxNeighup[upA][b]:upB));
                  };
                
                auto loadEdge=
                  [&](su3 out,
                      const int k)
                  {
                    const int i=(target+k)%4;
                    if(i==0)
                      su3_copy(out,links[base][a]);
                    else if(i==1)
                      su3_copy(out,links[upA][b]);
                    else if(i==2)
                      unsafe_su3_hermitian(out,links[upB][a]);
                    else
                      unsafe_su3_hermitian(out,links[base][b]);
                  };
                
                const auto& g0=insertion[corner(0)][pair];
                const auto& g1=insertion[corner(1)][pair];
                const auto& g2=insertion[corner(2)][pair];
                const auto& g3=insertion[corner(3)][pair];
                
                // Insertions at the two ends of e1
                su3 e1,first;
                loadEdge(e1,1);
                unsafe_su3_dag_prod_su3(first,g1,e1);
                su3_summ_the_prod_su3_dag(first,e1,g2);
                
                // Carried through e2, plus the insertion after it
                su3 e2,e12,second;
                loadEdge(e2,2);
                unsafe_su3_prod_su3(e12,e1,e2);
                unsafe_su3_prod_su3(second,first,e2);
                su3_summ_the_prod_su3_dag(second,e12,g3);
                
                // Carried through e3, plus the insertion closing the loop
                su3 e3,path,sum;
                loadEdge(e3,3);
                unsafe_su3_prod_su3(sum,second,e3);
                unsafe_su3_prod_su3(path,e12,e3);
                su3_summ_the_prod_su3_dag(sum,path,g0);
                
                // Edges 0,1 run along the link, edges 2,3 against it and take the conjugate
                if(target<2)
                  su3_summassign(force,sum);
                else
                  su3_summassign_su3_dag(force,sum);
              }
          }
      
      su3_copy(out,force);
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
    
    /// Add the weighted gradient of the Schur pseudofermion action with respect to the clover components of one site
    template <typename G,
              typename S>
    CUDA_HOST_AND_DEVICE void add_point_pseudofermion_gradient(G&& gradient,
                                                               const S& x,
                                                               const S& y,
                                                               const double weight)
    {
      /// Add scale*x*conj(y) to one colour-matrix entry
      auto addOuter=
        [](auto&& g,
           const int row,
           const int col,
           const auto& x,
           const auto& y,
           const double scale)
        {
          g[row][col][RE]+=scale*(x[RE]*y[RE]+x[IM]*y[IM]);
          g[row][col][IM]+=scale*(x[IM]*y[RE]-x[RE]*y[IM]);
        };
      
      // Spins 2*chirality and 2*chirality+1 form the chiral block of components 2*chirality, 2*chirality+1
      for(int row=0;row<NCOL;row++)
        for(int col=0;col<NCOL;col++)
          for(int chirality=0;chirality<2;chirality++)
            {
              const int spin=2*chirality;
              const double scale=((chirality==0)?-2:2)*weight;
              addOuter(gradient[2*chirality],row,col,x[spin][row],y[spin][col],scale);
              addOuter(gradient[2*chirality],row,col,x[spin+1][row],y[spin+1][col],-scale);
              addOuter(gradient[2*chirality+1],row,col,x[spin+1][row],y[spin][col],scale);
              addOuter(gradient[2*chirality+1],row,col,y[spin+1][row],x[spin][col],scale);
            }
    }
    
    /// Add the weighted gradient of the pair determinant action with respect to the clover components of one even site
    ///
    /// The pair action -2*log|det T| varies by -2*Re Tr(T^-1*delta T): contract the inverse with the spin structure of each component
    template <typename G,
              typename V>
    CUDA_HOST_AND_DEVICE void add_point_determinant_gradient(G&& gradient,
                                                             const V& inverse,
                                                             const double weight)
    {
      for(int row=0;row<NCOL;row++)
        for(int col=0;col<NCOL;col++)
          for(int chirality=0;chirality<2;chirality++)
            {
              const auto& block=inverse[chirality];
              const int diag=2*chirality;
              const int off=diag+1;
              for(int spin=0;spin<2;spin++)
                {
                  const double sign=((spin==0)?-2:2)*weight;
                  gradient[diag][row][col][RE]+=sign*block[spin][col][spin][row][RE];
                  gradient[diag][row][col][IM]-=sign*block[spin][col][spin][row][IM];
                }
              const auto& lower=block[0][col][1][row];
              const auto& upper=block[1][row][0][col];
              gradient[off][row][col][RE]-=2*weight*(lower[RE]+upper[RE]);
              gradient[off][row][col][IM]-=2*weight*(-lower[IM]+upper[IM]);
            }
    }
  }
  
  void add_clover_pseudofermion_gradient(EoField<clover_term_t>& gradient,
                                         const EoField<spincolor>& X,
                                         const EoField<spincolor>& Y,
                                         const double weight)
  {
    for(int parity=0;parity<2;parity++)
      PAR(0,
          locVolh,
          CAPTURE(parity,
                  weight,
                  TO_READ(X),
                  TO_READ(Y),
                  TO_WRITE(gradient)),
          site,
          {
            add_point_pseudofermion_gradient(gradient[parity][site],X[parity][site],Y[parity][site],weight);
          });
  }
  
  void add_clover_determinant_gradient(EoField<clover_term_t>& gradient,
                                       const EvnField<inv_clover_term_t>& inverse,
                                       const double weight)
  {
    PAR(0,
        locVolh,
        CAPTURE(weight,
                TO_READ(inverse),
                TO_WRITE(gradient)),
        site,
        {
          add_point_determinant_gradient(gradient[EVN][site],inverse[site],weight);
        });
  }
  
  void add_clover_gradient_force(EoField<quad_su3>& force,
                                 const EoField<quad_su3>& phasedConf,
                                 const EoField<quad_u1>& phase,
                                 const EoField<clover_term_t>& gradient,
                                 const double cSW)
  {
    // The derivative is linear in the insertion: all contributions go through the clover loops once
    LxField<as2t_su3> insertion("clover insertion",WITH_HALO_EDGES);
    for(int parity=0;parity<2;parity++)
      PAR(0,
          locVolh,
          CAPTURE(parity,
                  cSW,
                  TO_READ(gradient),
                  TO_WRITE(insertion)),
          site,
          {
            clover_to_leaf_insertion(insertion[loclx_of_loceo[parity][site]],gradient[parity][site],cSW);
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
        add_backfield_without_stagphases_to_conf(conf,phase);
        EoField<clover_term_t> clover("determinant force clover");
        clover_term(clover,q.cSW,conf);
        EvnField<inv_clover_term_t> inverse("determinant force even inverse");
        invert_twisted_clover_term(inverse,q.mass,q.kappa,clover.evenPart);
        
        EoField<clover_term_t> gradient("clover determinant gradient");
        gradient.reset();
        add_clover_determinant_gradient(gradient,inverse,q.deg/2.0);
        add_clover_gradient_force(force,conf,phase,gradient,q.cSW);
        rem_backfield_without_stagphases_from_conf(conf,phase);
      }
  }
}
