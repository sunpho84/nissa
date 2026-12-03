#ifndef _HEX_HPP
#define _HEX_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include "base/field.hpp"
#include "geometry/geometry_mix.hpp"
#include "operations/su3_paths/plaquette.hpp"
#include "new_types/su3.hpp"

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
  
  template <typename F,
	    typename...Tail>
  void sme(LxField<su3>& lOut,
	   const double& alpha,
	   const F& V,
	   const LxField<su3>& U,
	   const int& mu,
	   const Tail&...a)
  {
    lOut.reset();
    
    for(int sigma=0;sigma<NDIM;sigma++)
      {
	bool toDo=true;
	for(const auto& i : {mu,a...})
	  toDo&=(i!=sigma);
	
	if(toDo)
	  PAR(0,locVol,
	      CAPTURE(mu,
		      sigma,
		      A=V(sigma,mu,a...).getReadable(),
		      B=V(mu,a...,sigma).getReadable(),
		      TO_WRITE(lOut)),
	      iVol,
	      {
		su3 temp;
		
		const int muUp=loclxNeighup[iVol][mu];
		
		unsafe_su3_prod_su3(temp,A[iVol],B[loclxNeighup[iVol][sigma]]);
		su3_summ_the_prod_su3_dag(lOut[iVol],temp,A[muUp]);
		
		const int sigmaDw=loclxNeighdw[iVol][sigma];
		const int sigmaDwMuUp=loclxNeighdw[muUp][sigma];
		
		unsafe_su3_dag_prod_su3(temp,A[sigmaDw],B[sigmaDw]);
		su3_summ_the_prod_su3(lOut[iVol],temp,A[sigmaDwMuUp]);
	      });
      }
    
    PAR(0,
	locVol,
	CAPTURE(TO_WRITE(lOut),
		TO_READ(U),
		alpha),
	iVol,
      {
	su3 temp1,temp2;
	
	unsafe_su3_prod_su3_dag(temp1,lOut[iVol],U[iVol]);
	unsafe_su3_traceless_anti_hermitian_part(temp2,temp1);
	
	su3 Q;
	unsafe_su3_traceless_anti_hermitian_part(Q,temp2);
	su3_prodassign_idouble(Q,-alpha);
	
	safe_hermitian_exact_i_exponentiate(Q,Q);
	unsafe_su3_prod_su3(lOut[iVol],Q,U[iVol]);
      });
  }
  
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
  
  /// Hex smear the conf
  template <template<typename> typename F>
  void hex_smear_single_level(F<quad_su3>& sm_conf,
				   const F<quad_su3>& conf,
				   const double& alpha1,
				   const double& alpha2,
				   const double& alpha3,
				   const WhichDirs& dirs)
  {
    const int nDecLevels=4;
    
    const int nDecsPerLevel[]=
      {NDIM,
       NDIM*(NDIM-1),
       NDIM*(NDIM-1),
       NDIM};
    
    const int nDecTot=
		nDecsPerLevel[0]+nDecsPerLevel[1]+nDecsPerLevel[2]+nDecsPerLevel[3];
    std::vector<LxField<su3>> linksAllDecs(nDecTot,{"Dec",WITH_HALO_EDGES});
    
    std::vector<LxField<su3>*> linksDecsPerLev(nDecLevels);
    linksDecsPerLev[0]=&linksAllDecs[0];
    for(int iDecLev=1;iDecLev<nDecLevels;iDecLev++)
      linksDecsPerLev[iDecLev]=linksDecsPerLev[iDecLev-1]+nDecsPerLevel[iDecLev-1];
    
    auto communicateDecsForLev=
      [linksDecsPerLev,
       nDecsPerLevel](const int& iLev)
      {
	for(int iDec=0;iDec<nDecsPerLevel[iLev];iDec++)
	  {
	    LxField<su3>& o=linksDecsPerLev[iLev][iDec];
	    o.invalidateHalo();
	    o.updateEdges();
	  }
      };
    
    /////////////////////////////////////////////////////////////////
    
    /// Level0
    
    const HexLinks<0> links0{linksDecsPerLev[0]};
    
    for(int mu=0;mu<NDIM;mu++)
      if constexpr(std::is_same_v<F<quad_su3>,LxField<quad_su3>>)
	PAR(0,
	  locVol,
	  CAPTURE(mu,
		  TO_READ(conf),
		  u=links0(mu).getWritable()),
	  A,
	  {
	    su3_copy(u[A],conf[A][mu]);
	  });
      else
	for(int par=0;par<2;par++)
	  PAR(0,
	      locVolh,
	      CAPTURE(mu,
		      par,
		      TO_READ(conf),
		      u=links0(mu).getWritable()),
	      A,
	      {
		su3_copy(u[loclx_of_loceo[par][A]],conf[par][A][mu]);
	      });
  
    communicateDecsForLev(0);
    
    /////////////////////////////////////////////////////////////////
    
    /// Level1
    
    const HexLinks<1> links1{linksDecsPerLev[1]};
    
    for(int mu=0;mu<NDIM;mu++)
      for(int iNu=0;iNu<NDIM-1;iNu++)
	for(int iRho=0;iRho<NDIM-2;iRho++)
	  {
	    const int nu=perpDirs[mu][iNu];
	    const int rho=perp2Dirs[mu][iNu][iRho];
	    
	    if(rho>nu)
	      sme(links1(mu,nu,rho),
		  dirs[mu]?(alpha3/2):0.0,
		  links0,
		  links0(mu),
		  mu,
		  nu,
		  rho);
	  }
    
    communicateDecsForLev(1);
    
    /////////////////////////////////////////////////////////////////
    
    //Level2
    
    const HexLinks<2> links2{linksDecsPerLev[2]};
    
    for(int mu=0;mu<NDIM;mu++)
      for(int iNu=0;iNu<NDIM-1;iNu++)
	{
	  const int nu=perpDirs[mu][iNu];
	  sme(links2(mu,nu),
	      dirs[mu]?(alpha2/4):0.0,
	      links1,
	      links0(mu),
	      mu,
	      nu);
	}
    
    communicateDecsForLev(2);
    
    /////////////////////////////////////////////////////////////////
    
    /// Level3
    
    const HexLinks<3> links3{linksDecsPerLev[3]};
    
    for(int mu=0;mu<NDIM;mu++)
      sme(links3(mu),
	  dirs[mu]?(alpha1/6):0.0,
	  links2,
	  links0(mu),
	  mu);
    
    /////////////////////////////////////////////////////////////////
    
    for(int mu=0;mu<NDIM;mu++)
	PAR(0,
	    locVol,
	    CAPTURE(mu,
		    TO_WRITE(sm_conf),
		    u=links3(mu).getReadable()),
	    A,
	    {
	      if constexpr(std::is_same_v<F<quad_su3>,LxField<quad_su3>>)
		su3_copy(sm_conf[A][mu],u[A]);
	      else
		su3_copy(sm_conf[loclx_parity[A]][loceo_of_loclx[A]][mu],u[A]);
	      });
  }
}

#endif
