#ifndef _STOUT_HPP
#define _STOUT_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <sstream>

#include "base/field.hpp"
#include "geometry/geometry_eo.hpp"
#include "geometry/geometry_lx.hpp"
#include "new_types/su3_op.hpp"
#include "routines/ios.hpp"

namespace nissa
{
  //structure to store data for stouting
  struct stout_link_staples
  {
    su3 C;
    su3 Omega;
    su3 Q;
  };
  
  //parameters to stout
  struct stout_pars_t
  {
    int nlevels;
    
    int def_nlevels() const
    {
      return 0;
    }
    
    double rho;
    
    double def_rho() const
    {
      return 0;
    }
    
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
	  os<<"Stout\n";
	  if(full or nlevels!=def_nlevels()) os<<" NLevels\t=\t"<<nlevels<<"\n";
	  if(full or rho!=def_rho()) os<<" Rho\t\t=\t"<<rho<<"\n";
	}
      
      return os.str();
    }
    
    int is_nonstandard() const
    {
      return
	nlevels!=def_nlevels() or
	rho!=def_rho();
    }
    
    template <typename T>
    void smear_single_level(T& out,
			    const T& in,
			    const WhichDirs& dirs=allDirs) const
    {
      stout_smear_single_level(out,in,rho,dirs);
    }
    
    template <typename T>
    void smear(T& out,
	       const T& in,
	       const WhichDirs& dirs=allDirs) const
    {
      const int niter=nlevels;
      
      if(niter<1)
	{
	  VERBOSITY_LV2_MASTER_PRINTF("Skipping stout smearing (0 iter required)\n");
	  out=in;
	}
      else
	{
	  T temp("temp", WITH_HALO_EDGES);
	  for(int iter=0;iter<niter;iter++)
	    {
	      temp=(iter==0)?in:out;
	      smear_single_level(out,temp,dirs);
	      
	      // Reuse the halo-bearing workspace for the diagnostic plaquette
	      if(VERBOSITY_LV2)
		{
		  temp=out;
		  MASTER_PRINTF("stout_sme_step %d, plaquette: %16.16lg\n",iter+1,global_plaquette(temp));
		}
	    }
	}
    }
    
    stout_pars_t() :
      nlevels(def_nlevels()),
      rho(def_rho())
    {
    }
  };
  
  //eo
  void stout_smear_whole_stack(eo_ptr<quad_su3> *out,eo_ptr<quad_su3> in,stout_pars_t *stout_pars,const WhichDirs& dirs=allDirs);
  
  void stout_smear(EoField<quad_su3>& ext_out,
		   const EoField<quad_su3>& ext_in,
		   const stout_pars_t& stout_pars,
		   const WhichDirs& dirs=allDirs);
  
  void stout_smear_single_level(EoField<quad_su3>& out,
				const EoField<quad_su3>& ext_in,
				const double& rho,
				const WhichDirs& dirs=allDirs);
    
  //compute the staples for the link U_A_mu weighting them with rho
  template <typename S,
	    typename C>
  CUDA_HOST_AND_DEVICE void stout_smear_compute_weighted_staples(S&& staples,
								 const C& conf,
								 const int& p,
								 const int& A,
								 const int& mu,
								 const double& rho)
  {
    //put staples to zero
    su3_put_to_zero(staples);
    
    //summ the 6 staples, each weighted with rho (eq. 1)
    su3 temp1,temp2;
    for(int nu=0;nu<4;nu++)                   //  E---F---C
      if(nu!=mu)                              //  |   |   | mu
	{                                     //  D---A---B
	  int B=loceo_neighup[p][A][nu];      //        nu
	  int F=loceo_neighup[p][A][mu];
	  unsafe_su3_prod_su3(    temp1,conf[p][A][nu],conf[!p][B][mu]);
	  unsafe_su3_prod_su3_dag(temp2,temp1,         conf[!p][F][nu]);
	  su3_summ_the_prod_double(staples,temp2,rho);
	  
	  int D=loceo_neighdw[p][A][nu];
	  int E=loceo_neighup[!p][D][mu];
	  unsafe_su3_dag_prod_su3(temp1,conf[!p][D][nu],conf[!p][D][mu]);
	  unsafe_su3_prod_su3(    temp2,temp1,          conf[ p][E][nu]);
	  su3_summ_the_prod_double(staples,temp2,rho);
	}
  }
  
  void stout_smear_conf_stack_allocate(std::vector<EoField<quad_su3>*>& out,
				       EoField<quad_su3>& in,
				       const int& nlev);
  
  void stout_smear_conf_stack_free(std::vector<EoField<quad_su3>*>& out,
				   const int& nlev);
  
  void stouted_force_remap(eo_ptr<quad_su3> F,eo_ptr<quad_su3> *sme_conf,stout_pars_t *stout_pars);
  void stouted_force_remap_step(EoField<quad_su3>& F,
				const EoField<quad_su3>& conf,
				const double& rho);
  //lx
  
  void stout_smear_whole_stack(std::vector<EoField<quad_su3>*>& out,
			       const EoField<quad_su3>& in,
			       const stout_pars_t& stout_pars,
			       const WhichDirs& dirs=allDirs);
  
  void stout_smear(LxField<quad_su3>& out,
		   const LxField<quad_su3>& in,
		   const stout_pars_t& stout_pars,
		   const WhichDirs& dirs=allDirs);
  
  void stout_smear_single_level(LxField<quad_su3>& out,
				const LxField<quad_su3>& in,
				const double& rho,
				const WhichDirs& dirs=allDirs);
  
  //partial derivative of the force
  template <typename C>
  CUDA_HOST_AND_DEVICE void stout_smear_compute_staples(stout_link_staples& out,
							const C& conf,
							const int& p,
							const int& A,
							const int& mu,
							const double& rho)
  {
    //compute the staples
    stout_smear_compute_weighted_staples(out.C,conf,p,A,mu,rho);
    
    //build Omega (eq. 2.b)
    unsafe_su3_prod_su3_dag(out.Omega,out.C,conf[p][A][mu]);
    
    //compute Q (eq. 2.a)
    su3 iQ;
    unsafe_su3_traceless_anti_hermitian_part(iQ,out.Omega);
    su3_prod_idouble(out.Q,iQ,-1);
  }
  
  void stout_smear_conf_stack_allocate(std::vector<LxField<quad_su3>*>& out,
				       LxField<quad_su3>& in,
				       const int& nlev);
  
  void stout_smear_conf_stack_free(std::vector<LxField<quad_su3>*>& out);
  
  void stouted_force_remap(quad_su3 *F,quad_su3 **sme_conf,stout_pars_t *stout_pars);
  
  void stouted_force_remap(EoField<quad_su3>& F,
			   const std::vector<EoField<quad_su3>*>& sme_conf,
			   const stout_pars_t& stout_pars);
  
  /////////////////////////////////////////////////////////////////
  

}

#endif
