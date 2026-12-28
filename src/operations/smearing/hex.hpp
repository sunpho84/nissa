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
  
  /// Build the decorated stages from the original links stored at the start of links
  void hex_build_decorations(LxField<su3>* links,
                             const std::array<double,3>& alpha,
                             const WhichDirs& dirs);
  
  /// Reverse the decorated stages one source staple pair at a time
  /// derivatives and links use the same stage ordering as HexSmearLevel::links
  /// Incoming derivative fields are consumed and reused for the staple derivatives
  void hex_remap_force(LxField<su3>* derivatives,
                       LxField<su3>* links,
                       const std::array<double,3>& alpha,
                       const WhichDirs& dirs);
  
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
      links(2*NDIM+2*NDIM*(NDIM-1),
	    {"hex_decoration",WITH_HALO_EDGES}),
      alpha{alpha1,alpha2,alpha3},
      dirs{dirs}
    {
    }
    
    /// Build all decorations from the input gauge configuration
    void smear(const LxField<quad_su3>& in)
    {
      START_TIMING(hex_time,nhex);
      
      for(int mu=0;mu<NDIM;mu++)
        PAR(0,
            locVol,
            CAPTURE(mu,
                    TO_READ(in),
                    out=links[mu].getWritable()),
            x,
        {
          su3_copy(out[x],in[x][mu]);
        });
      
      hex_build_decorations(links.data(),alpha,dirs);
      
      STOP_TIMING(hex_time);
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
      
      for(int mu=0;mu<NDIM;mu++)
        PAR(0,
            locVol,
            CAPTURE(mu,
                    TO_READ(force),
                    out=derivatives[NDIM+2*NDIM*(NDIM-1)+mu].getWritable()),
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
                    in=derivatives[mu].getReadable()),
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

	  // Same keys as the parser
	  if(full or nlevels!=def_nlevels())
	    os<<" NLevels\t=\t"<<nlevels<<"\n";
	  if(full or alpha1!=def_alpha1() or alpha2!=def_alpha2() or alpha3!=def_alpha3())
	    os<<" Alphas\t\t=\t{"<<alpha1<<","<<alpha2<<","<<alpha3<<"}\n";
	}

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
	      
	      // Reuse the halo-bearing workspace for the diagnostic plaquette
	      if(VERBOSITY_LV2)
		{
		  temp=out;
		  MASTER_PRINTF("hex_sme_step %d, plaquette: %16.16lg\n",iter+1,global_plaquette(temp));
		}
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
