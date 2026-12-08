#ifdef HAVE_CONFIG_H
# include <config.hpp>
#endif

#include "hex.hpp"
#include "new_types/su3_op.hpp"

namespace nissa
{
  // Link indexing and common staple construction
  
  /// Access HEX links using the decoration level's indexing
  template <int level>
  struct HexLinks
  {
    static_assert(level>=0 and level<=3);
    
    /// View on link fields for this level
    LxField<su3>* links;
    
    /// Select a link using the exclusion labels required by this level
    LxField<su3>& operator()(const int mu,
			     const int nu=0,
			     const int rho=0,
			     const int =0) const
    {
      switch(level)
        {
        case 0:
        case 3:
          return links[mu];
        case 1:
          {
            // Remove mu,nu,rho from the four direction bits to find sigma
            // Store sigma's index in the list of directions perpendicular to mu
            const int e=15^((1<<mu)+(1<<nu)+(1<<rho));
            const int sigma=(e==2)+2*(e==4)+3*(e==8);
            const int iSigma=sigma-(sigma>mu);
            
            return links[iSigma+(NDIM-1)*mu];
          }
        case 2:
          {
            const int iNu=nu-(nu>mu);
            
            return links[iNu+(NDIM-1)*mu];
          }
        default:
          CRASH("Invalid HEX decoration level %d",level);
        }
    }
  };
  
  /// A staple side direction must differ from its link direction and exclusions
  template <typename... Tail>
  constexpr bool hex_staple_uses_direction(const int sigma,
					   const int mu,
					   const Tail...excluded)
  {
    return ((sigma!=mu) and ... and (sigma!=excluded));
  }
  
  /// Sum the restricted forward and backward staples for one decoration
  template <typename F,
            typename... Tail>
  void hex_compute_staples(LxField<su3>& out,
                           const F& links,
                           const int mu,
                           const Tail&...excluded)
  {
    out.reset();
    
    for(int sigma=0;sigma<NDIM;sigma++)
      {
        if(hex_staple_uses_direction(sigma,mu,excluded...))
          PAR(0,
              locVol,
              CAPTURE(mu,
                      sigma,
                      A=links(sigma,mu,excluded...).getReadable(),
                      B=links(mu,excluded...,sigma).getReadable(),
                      TO_WRITE(out)),
              x,
          {
            const int muUp=loclxNeighup[x][mu];
            const int sigmaDw=loclxNeighdw[x][sigma];
            const int sigmaDwMuUp=loclxNeighdw[muUp][sigma];
            su3 temp;
            unsafe_su3_prod_su3(temp,A[x],B[loclxNeighup[x][sigma]]);
            su3_summ_the_prod_su3_dag(out[x],temp,A[muUp]);
            unsafe_su3_dag_prod_su3(temp,A[sigmaDw],B[sigmaDw]);
            su3_summ_the_prod_su3(out[x],temp,A[sigmaDwMuUp]);
          });
      }
  }
  
  /// Apply the exponential to a base link using a restricted staple sum
  template <typename F,
            typename... Tail>
  void hex_smear_decoration(LxField<su3>& out,
                            const double weight,
                            const F& links,
                            const LxField<su3>& base,
                            const int mu,
                            const Tail&...excluded)
  {
    hex_compute_staples(out,links,mu,excluded...);
    PAR(0,
        locVol,
        CAPTURE(weight,
                TO_READ(base),
                TO_WRITE(out)),
        x,
    {
      su3 omega,iQ,Q,expQ;
      unsafe_su3_prod_su3_dag(omega,out[x],base[x]);
      unsafe_su3_traceless_anti_hermitian_part(iQ,omega);
      su3_prod_idouble(Q,iQ,-weight);
      safe_hermitian_exact_i_exponentiate(expQ,Q);
      unsafe_su3_prod_su3(out[x],expQ,base[x]);
    });
  }
  
  /// Exchange the edges needed by the next decoration stage
  void hex_update_edges(LxField<su3>* links,
                         const int count)
  {
    for(int i=0;i<count;i++)
      links[i].updateEdges();
  }
  
  // Forward HEX smearing
  
  /// Build the three decoration stages after the original links have been copied
  void hex_build_decorations(LxField<su3>* links,
                             const std::array<double,3>& alpha,
                             const WhichDirs& dirs)
  {
    const HexLinks<0> links0{links};
    const HexLinks<1> links1{links+NDIM};
    const HexLinks<2> links2{links+NDIM+NDIM*(NDIM-1)};
    const HexLinks<3> links3{links+NDIM+2*NDIM*(NDIM-1)};
    
    hex_update_edges(links0.links,NDIM);
    for(int mu=0;mu<NDIM;mu++)
      for(int nu=0;nu<NDIM;nu++)
        for(int rho=nu+1;rho<NDIM;rho++)
          if(mu!=nu and mu!=rho)
            hex_smear_decoration(links1(mu,nu,rho),dirs[mu]?alpha[2]/2:0,
                                 links0,links0(mu),mu,nu,rho);
    
    hex_update_edges(links1.links,NDIM*(NDIM-1));
    for(int mu=0;mu<NDIM;mu++)
      for(int nu=0;nu<NDIM;nu++)
        if(mu!=nu)
          hex_smear_decoration(links2(mu,nu),dirs[mu]?alpha[1]/4:0,
                               links1,links0(mu),mu,nu);
    
    hex_update_edges(links2.links,NDIM*(NDIM-1));
    for(int mu=0;mu<NDIM;mu++)
      hex_smear_decoration(links3(mu),dirs[mu]?alpha[0]/6:0,
                           links2,links0(mu),mu);
  }
  
  void hex_smear_single_level(LxField<quad_su3>& out,
                              const LxField<quad_su3>& in,
                              const double& alpha1,
                              const double& alpha2,
                              const double& alpha3,
                              const WhichDirs& dirs)
  {
    HexSmearLevel level(alpha1,alpha2,alpha3,dirs);
    level.smear(in);
    level.copy_output(out);
  }
  
  void hex_smear_single_level(EoField<quad_su3>& out,
                              const EoField<quad_su3>& in,
                              const double& alpha1,
                              const double& alpha2,
                              const double& alpha3,
                              const WhichDirs& dirs)
  {
    LxField<quad_su3> inLx("hex_in");
    LxField<quad_su3> outLx("hex_out");
    paste_eo_parts_into_lx_vector(inLx,in);
    hex_smear_single_level(outLx,inLx,alpha1,alpha2,alpha3,dirs);
    split_lx_vector_into_eo_parts(out,outLx);
  }
  
  void hex_smear(LxField<quad_su3>& out,
                 const LxField<quad_su3>& in,
                 const hex_pars_t& pars,
                 const WhichDirs& dirs)
  {
    pars.smear(out,in,dirs);
  }
  
  // Reverse HEX force propagation
  
  /// Reverse the exponential, accumulating its base derivative and writing dS/dStaples
  /// K may alias incoming: all reads of incoming[x] precede the assignment to K[x]
  template <typename F,
            typename...Tail>
  void hex_reverse_exponential(LxField<su3>& forceBase,
                               LxField<su3>& K,
                               LxField<su3>& incoming,
                               const double weight,
                               const F& links,
                               const LxField<su3>& base,
                               const int mu,
                               const Tail&...excluded)
  {
    LxField<su3> staples("hex_staples");
    hex_compute_staples(staples,links,mu,excluded...);
    
    PAR(0,
        locVol,
        CAPTURE(weight,
                TO_READ(staples),
                TO_READ(base),
                TO_READ(incoming),
                TO_WRITE(forceBase),
                TO_WRITE(K)),
        x,
    {
      su3 omega,iQ,Q,Lambda,expQ,temp,value;
      unsafe_su3_prod_su3_dag(omega,staples[x],base[x]);
      unsafe_su3_traceless_anti_hermitian_part(iQ,omega);
      su3_prod_idouble(Q,iQ,-weight);
      hermitian_exp_ingredients ingredients;
      ingredients.prepareIngredients(Q);
      su3 contraction;
      unsafe_su3_prod_su3(contraction,base[x],incoming[x]);
      ingredients.computeLambda(Lambda,contraction);
      safe_hermitian_exact_i_exponentiate(expQ,Q);
      
      // Derivative of exp(iQ)*U, including U inside C*Udagger
      unsafe_su3_prod_su3(value,incoming[x],expQ);
      su3_summassign(forceBase[x],value);
      unsafe_su3_dag_prod_su3(temp,staples[x],Lambda);
      su3_summ_the_prod_idouble(forceBase[x],temp,weight);
      
      // Unprojected derivative with respect to the unweighted staple sum
      unsafe_su3_dag_prod_su3(temp,base[x],Lambda);
      su3_prod_idouble(K[x],temp,-weight);
    });
    
  }
  
  /// Accumulate the derivatives of one restricted forward/backward staple pair
  ///
  /// Write S=sideLinks, M=centralLinks, K=stapleDerivative, m=mu, s=sigma
  /// The forward operation contributes
  ///   Cplus(x)=S(x)*M(x+s)*S(x+m)^dag
  ///   Cminus(x)=S(x-s)^dag*M(x-s)*S(x-s+m)
  /// and the incoming derivative satisfies
  ///   dAction=sum_x ReTr(K(x)*d(Cplus(x)+Cminus(x)))
  /// Differentiating the six link occurrences gives four contributions to
  /// sideForce and two to centralForce, with dAction=ReTr(force*dlink)
  /// For a daggered occurrence, use ReTr(H*dlink^dag)=ReTr(H^dag*dlink)
  /// This explains the daggered K factors in the corresponding contributions
  ///
  /// Stout expands the same chain rule directly in terms of rho and Lambda
  /// and accumulates into one gauge-configuration force, indexed by direction
  /// Here the caller has already differentiated the exponential and formed
  /// K=-i*weight*U^dag*Lambda, including the smearing coefficient
  /// Its dagger supplies the opposite sign of i where needed, so this kernel
  /// has no additional explicit rho factors or signs
  /// HEX staples use decorated links with direction-dependent exclusion labels
  /// Their side and central derivatives must reach the matching decorated
  /// fields before the preceding HEX stage can be reversed
  /// The direct derivative of the base U is handled separately by the caller
  ///
  /// Each iteration fixes the destination link at y and gathers the origins x
  /// of all staples containing it, as labelled below
  /// This avoids scattering concurrent updates to neighboring sites
  /// Accumulate into the existing derivative fields so other staples and
  /// decorations can contribute too; do not project onto the Lie algebra here
  void hex_reverse_staples(LxField<su3>& sideForce,
                           LxField<su3>& centralForce,
                           const LxField<su3>& sideLinks,
                           const LxField<su3>& centralLinks,
                           const LxField<su3>& stapleDerivative,
                           const int mu,
                           const int sigma)
  {
    PAR(0,
        locVol,
        CAPTURE(mu,
                sigma,
                TO_READ(sideLinks),
                TO_READ(centralLinks),
                TO_READ(stapleDerivative),
                TO_WRITE(sideForce),
                TO_WRITE(centralForce)),
        y,
    {
      const int muUp=loclxNeighup[y][mu];
      const int sigmaUp=loclxNeighup[y][sigma];
      su3 temp,value,sideSum,centralSum;
      su3_copy(sideSum,sideForce[y]);
      su3_copy(centralSum,centralForce[y]);
      
      // S=sideLinks, M=centralLinks, K=stapleDerivative; m=mu, s=sigma
      // A prime denotes a dagger; * marks the varied link
      // mu points right and sigma up; K closes the staple from x+mu to x
      // x is the staple origin; y is the origin of the link receiving the force
      
      // Four side-link contributions
      {
        const int muDw=loclxNeighdw[y][mu];
        const int muDwSigmaUp=loclxNeighup[muDw][sigma];
        
        // Forward staple, x=y: vary S(x)                                                   x+s o----M---->o
        unsafe_su3_prod_su3_dag(temp,centralLinks[sigmaUp],sideLinks[muUp]);             //     ^ S*      | S'
        unsafe_su3_prod_su3(value,temp,stapleDerivative[y]);                             //     |         v
        su3_summassign(sideSum,value);                                                   //   x o<---K----o x+m
        
        // Forward staple, x=y-mu: vary S(x+mu)'                                            x+s o----M---->o
        unsafe_su3_dag_prod_su3_dag(temp,centralLinks[muDwSigmaUp],sideLinks[muDw]);     //     ^ S       | S'*
        unsafe_su3_prod_su3_dag(value,temp,stapleDerivative[muDw]);                      //     |         v
        su3_summassign(sideSum,value);                                                   //   x o<---K----o x+m
        
        // Backward staple, x=y+sigma: vary S(x-sigma)'                                       x o<---K----o x+m
        unsafe_su3_dag_prod_su3_dag(temp,stapleDerivative[sigmaUp],sideLinks[muUp]);     //     | S'*     ^ S
        unsafe_su3_prod_su3_dag(value,temp,centralLinks[y]);                             //     v         |
        su3_summassign(sideSum,value);                                                   // x-s o----M---->o
        
        // Backward staple, x=y+sigma-mu: vary S(x-sigma+mu)                                  x o<---K----o x+m
        unsafe_su3_prod_su3_dag(temp,stapleDerivative[muDwSigmaUp],sideLinks[muDw]);     //     | S'      ^ S*
        unsafe_su3_prod_su3(value,temp,centralLinks[muDw]);                              //     v         |
        su3_summassign(sideSum,value);                                                   // x-s o----M---->o
      }
      
      // Two central-link contributions
      {
        const int sigmaDw=loclxNeighdw[y][sigma];
        const int sigmaDwMuUp=loclxNeighup[sigmaDw][mu];
        
        // Forward staple, x=y-sigma: vary M(x+sigma)                                       x+s o----M*--->o
        unsafe_su3_dag_prod_su3(temp,sideLinks[sigmaDwMuUp],stapleDerivative[sigmaDw]);  //     ^ S       | S'
        unsafe_su3_prod_su3(value,temp,sideLinks[sigmaDw]);                              //     |         v
        su3_summassign(centralSum,value);                                                //   x o<---K----o x+m
        
        // Backward staple, x=y+sigma: vary M(x-sigma)                                        x o<---K----o x+m
        unsafe_su3_prod_su3(temp,sideLinks[muUp],stapleDerivative[sigmaUp]);             //     | S'      ^ S
        unsafe_su3_prod_su3_dag(value,temp,sideLinks[y]);                                //     v         |
        su3_summassign(centralSum,value);                                                // x-s o----M*--->o
      }
      
      su3_copy(sideForce[y],sideSum);
      su3_copy(centralForce[y],centralSum);
    });
  }
  
  /// Reverse one exponential and accumulate its base and staple derivatives
  /// Derivatives use ReTr(force*dlink), before multiplication by the original link
  /// Incoming storage is overwritten only after its pointwise uses finish
  /// Staple contributions accumulate into the preceding stage, which is disjoint
  template <typename F,
            typename...Tail>
  void hex_reverse_decoration(LxField<su3>& forceBase,
                              const F& forceLinks,
                              LxField<su3>& incoming,
                              const double weight,
                              const F& links,
                              const LxField<su3>& base,
                              const int mu,
                              const Tail&...excluded)
  {
    // The incoming derivative is consumed here; its storage then holds K
    auto& K=incoming;
    hex_reverse_exponential(forceBase,K,K,weight,links,base,mu,excluded...);
    
    K.updateEdges();
    for(int sigma=0;sigma<NDIM;sigma++)
      if(hex_staple_uses_direction(sigma,mu,excluded...))
	hex_reverse_staples(forceLinks(sigma,mu,excluded...),
			    forceLinks(mu,excluded...,sigma),
			    links(sigma,mu,excluded...),
			    links(mu,excluded...,sigma),
			    K,
			    mu,
			    sigma);
  }
  
  /// Reverse all three decorated stages, consuming each incoming derivative as K
  void hex_remap_force(LxField<su3>* derivatives,
                       LxField<su3>* links,
                       const std::array<double,3>& alpha,
                       const WhichDirs& dirs)
  {
    const HexLinks<0> links0{links};
    const HexLinks<0> force0{derivatives};
    
    const HexLinks<1> links1{links+NDIM};
    const HexLinks<1> force1{derivatives+NDIM};
    
    const HexLinks<2> links2{links+NDIM+NDIM*(NDIM-1)};
    const HexLinks<2> force2{derivatives+NDIM+NDIM*(NDIM-1)};
    
    const HexLinks<3> force3{derivatives+NDIM+2*NDIM*(NDIM-1)};
    
    START_TIMING(hex_remap_time,nhex_remap);
    
    for(int mu=0;mu<NDIM;mu++)
      hex_reverse_decoration(force0(mu),force2,force3(mu),dirs[mu]?alpha[0]/6:0,
                              links2,links0(mu),mu);
    
    for(int mu=0;mu<NDIM;mu++)
      for(int nu=0;nu<NDIM;nu++)
        if(mu!=nu)
          hex_reverse_decoration(force0(mu),force1,force2(mu,nu),dirs[mu]?alpha[1]/4:0,
                                  links1,links0(mu),mu,nu);
    
    for(int mu=0;mu<NDIM;mu++)
      for(int nu=0;nu<NDIM;nu++)
        for(int rho=nu+1;rho<NDIM;rho++)
          if(mu!=nu and mu!=rho)
            hex_reverse_decoration(force0(mu),force0,force1(mu,nu,rho),dirs[mu]?alpha[2]/2:0,
                                    links0,links0(mu),mu,nu,rho);
    
    STOP_TIMING(hex_remap_time);
  }
}
