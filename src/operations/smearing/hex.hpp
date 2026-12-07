#ifndef _HEX_HPP
#define _HEX_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <array>
#include <sstream>

#include "base/field.hpp"
#include "geometry/geometry_mix.hpp"
#include "operations/su3_paths/plaquette.hpp"
#include "new_types/su3.hpp"
#include "new_types/su3_op.hpp"

namespace nissa
{
  /// Apply one HEX iteration to a lexicographic gauge configuration
  void hex_smear_single_level(LxField<quad_su3>& sm_conf,
			      const LxField<quad_su3>& conf,
			      const double& alpha1,
			      const double& alpha2,
			      const double& alpha3,
			      const WhichDirs& dirs=allDirs);
  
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
      int index;
      
      if constexpr(level==0 or level==3)
        index=mu;
      else if constexpr(level==1)
        {
          const int e=15^((1<<mu)+(1<<nu)+(1<<rho));
          const int sigma=(e==2)+2*(e==4)+3*(e==8);
          const int iSigma=sigma-(sigma>mu);
          index=iSigma+(NDIM-1)*mu;
        }
      else
        {
          const int iNu=nu-(nu>mu);
          index=iNu+(NDIM-1)*mu;
        }
      
      return links[index];
    }
  };
  
  /// Sum the restricted forward and backward staples for one decoration
  template <typename F,
            typename... Tail>
  void hex_compute_staples(LxField<su3>& out,
                           const F& links,
                           const int mu,
                           const Tail&... excluded)
  {
    out.reset();
    
    for(int sigma=0;sigma<NDIM;sigma++)
      {
        bool include=true;
        for(const int dir : {mu,excluded...})
          include&=(sigma!=dir);
        
        if(include)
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
                            const Tail&... excluded)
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
  
  /// Reverse the decorated stages one source staple pair at a time
  /// derivatives and links use the same stage ordering as HexSmearLevel::links
  /// Incoming derivative fields are consumed and reused for the staple derivatives
  void hex_remap_force(LxField<su3>* derivatives,
                       LxField<su3>* links,
                       const std::array<double,3>& alpha,
                       const WhichDirs& dirs);
  
  /// Exchange the edges needed by the next decoration stage
  void hex_update_edges(LxField<su3>* links,
                         const int count);
  
  /// Retain the decorated links for one HEX iteration and its reverse derivative
  struct HexSmearLevel
  {
    /// Original, inner, middle and final link fields, in that order
    std::vector<LxField<su3>> links;
    
    /// Coefficients used when constructing this level
    std::array<double,3> alpha;
    
    /// Directions smeared in this level
    WhichDirs dirs;
    
    /// Allocate the decorated fields and retain the numerical settings
    HexSmearLevel(const double alpha1,
                  const double alpha2,
                  const double alpha3,
                  const WhichDirs& dirs=allDirs) :
      links(2*NDIM+2*NDIM*(NDIM-1),{"hex_decoration",WITH_HALO_EDGES}),
      alpha{alpha1,alpha2,alpha3},
      dirs{dirs}
    {
    }
    
    /// Build all decorations from the input gauge configuration
    void smear(const LxField<quad_su3>& in)
    {
      const HexLinks<0> links0{links.data()};
      const HexLinks<1> links1{links.data()+NDIM};
      const HexLinks<2> links2{links.data()+NDIM+NDIM*(NDIM-1)};
      const HexLinks<3> links3{links.data()+NDIM+2*NDIM*(NDIM-1)};
      
      for(int mu=0;mu<NDIM;mu++)
        PAR(0,
            locVol,
            CAPTURE(mu,
                    TO_READ(in),
                    out=links0(mu).getWritable()),
            x,
        {
          su3_copy(out[x],in[x][mu]);
        });
      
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
    
    /// Copy the final decorations to the output gauge configuration
    void copy_output(LxField<quad_su3>& out) const
    {
      for(int mu=0;mu<NDIM;mu++)
        PAR(0,
            locVol,
            CAPTURE(mu,
                    TO_WRITE(out),
                    in=links[NDIM+2*NDIM*(NDIM-1)+mu].getReadable()),
            x,
        {
          su3_copy(out[x][mu],in[x]);
        });
    }
    
    /// Propagate an unprojected derivative back to the original links
    void remap(LxField<quad_su3>& force)
    {
      std::vector<LxField<su3>> derivatives(links.size(),{"hex_derivative",WITH_HALO_EDGES});
      for(auto& derivative : derivatives)
        derivative.reset();
      
      const HexLinks<0> force0{derivatives.data()};
      const HexLinks<3> force3{derivatives.data()+NDIM+2*NDIM*(NDIM-1)};
      for(int mu=0;mu<NDIM;mu++)
        PAR(0,
            locVol,
            CAPTURE(mu,
                    TO_READ(force),
                    out=force3(mu).getWritable()),
            x,
        {
          su3_copy(out[x],force[x][mu]);
        });
      
      hex_remap_force(derivatives.data(),links.data(),alpha,dirs);
      
      for(int mu=0;mu<NDIM;mu++)
        PAR(0,
            locVol,
            CAPTURE(mu,
                    TO_WRITE(force),
                    in=force0(mu).getReadable()),
            x,
        {
          su3_copy(force[x][mu],in[x]);
        });
    }
  };
  
  /// Smear one HEX iteration through the lexicographic implementation
  void hex_smear_single_level(EoField<quad_su3>& out,
                             const EoField<quad_su3>& in,
                             const double& alpha1,
                             const double& alpha2,
                             const double& alpha3,
                             const WhichDirs& dirs=allDirs);
  
  //parameters to hex
  struct hex_pars_t
  {
#define PROVIDE_ARG(TYPE,NAME,DEF)		\
    TYPE NAME;					\
    						\
    TYPE def_ ## NAME () const			\
    {						\
      return DEF;				\
    }
    
    PROVIDE_ARG(int,nlevels,0);
    PROVIDE_ARG(double,alpha1,0.3);
    PROVIDE_ARG(double,alpha2,0.3);
    PROVIDE_ARG(double,alpha3,0.3);
    
#undef PROVIDE_ARG
    
    int master_fprintf(FILE *fout,
		       const bool& full=false) const
    {
      return nissa::master_fprintf(fout,"%s",get_str().c_str());
    }
    
    std::string get_str(const bool& full=false) const
    {
      std::ostringstream os;
      if(full or is_nonstandard())
	{
	  os<<"Hex\n";
	  
#define PRINT_ARG(NAME)							\
	  if(full or NAME!=def_##NAME()) os<<" "#NAME"\t\t=\t"<<NAME<<"\n"
	  
	  PRINT_ARG(nlevels);
	  PRINT_ARG(alpha1);
	  PRINT_ARG(alpha2);
	  PRINT_ARG(alpha3);
	}
      
#undef PRINT_ARG
      
      return os.str();
    }
    
    int is_nonstandard() const
    {
#define CHECK_ARG(NAME)\
      NAME != def_##NAME()
      
      return
	CHECK_ARG(nlevels) or
	CHECK_ARG(alpha1) or
	CHECK_ARG(alpha2) or
	CHECK_ARG(alpha3);
    }
    
#undef CHECK_ARG
    
#define DEF_ARG(NAME)				\
    NAME(def_##NAME())
    
    hex_pars_t() :
      DEF_ARG(nlevels),
      DEF_ARG(alpha1),
      DEF_ARG(alpha2),
      DEF_ARG(alpha3)
    {
    }
    
    
    template <typename T>
    void smear_single_level(T& out,
			    const T& in,
			    const WhichDirs& dirs=allDirs) const
    {
      hex_smear_single_level(out,in,alpha1,alpha2,alpha3,dirs);
    }
    
    void smear(LxField<quad_su3>& out,
	       const LxField<quad_su3>& in,
	       const WhichDirs& dirs=allDirs) const
    {
      if(nlevels<1)
	{
	  VERBOSITY_LV2_MASTER_PRINTF("Skipping hex smearing (0 iter required)\n");
	  out=in;
	}
      else
	{
	  LxField<quad_su3> temp("temp", WITH_HALO_EDGES);
	  for(int iter=0;iter<nlevels;iter++)
	    {
	      temp=(iter==0)?in:out;
	      smear_single_level(out,temp,dirs);
	      VERBOSITY_LV2_MASTER_PRINTF("hex_sme_step %d, plaquette: %16.16lg\n",iter+1,global_plaquette(out));
	    }
	}
    }
    
    void smear(EoField<quad_su3>& outEo,
	       const EoField<quad_su3>& inEo,
	       const WhichDirs& dirs=allDirs) const
    {
      LxField<quad_su3> inLx("inLx");
      paste_eo_parts_into_lx_vector(inLx,inEo);
      LxField<quad_su3> outLx("outLx");
      smear(outLx,inLx,dirs);
      split_lx_vector_into_eo_parts(outEo,outLx);
    }
  };
  
  /// Apply the requested number of HEX iterations
  void hex_smear(LxField<quad_su3>& ext_out,
		 const LxField<quad_su3>& ext_in,
		 const hex_pars_t& hex_pars,
		 const WhichDirs& dirs=allDirs);
  
}

#endif
