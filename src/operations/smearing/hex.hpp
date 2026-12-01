#ifndef _HEX_HPP
#define _HEX_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include "base/field.hpp"
#include "new_types/su3.hpp"

namespace nissa
{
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
  };
  
  void hex_smear_conf_single_level(LxField<quad_su3>& sm_conf,
				   const LxField<quad_su3>& conf,
				   const double& alpha1,
				   const double& alpha2,
				   const double& alpha3);
}

#endif
