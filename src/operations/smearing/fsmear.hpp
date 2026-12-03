#ifndef _FSMEAR_HPP
#define _FSMEAR_HPP

#include <variant>

#include "operations/smearing/hex.hpp"
#include "operations/smearing/stout.hpp"

namespace nissa
{
  struct fsmear_pars_t
  {
    std::optional<std::variant<stout_pars_t,hex_pars_t>> pars;
    
    bool is_nonstandard() const
    {
      return pars and std::visit([](const auto& pars)
      {
	  return pars.is_nonstandard();
      },*pars);
    }
    
    std::string get_str(const bool& full=false) const
    {
      if(pars)
	return std::visit([](const auto& pars)
      {
	return pars.get_str();
      },*pars);
      else
	return {};
    }
    
    int nlevels() const
    {
      if(pars)
	return std::visit([](const auto& pars)
	{
	  return pars.nlevels;
	},*pars);
      else
	return 0;
    }
    
    template <typename T>
    void smear(T& out,
	       const T& in,
	       const WhichDirs& dirs=allDirs) const
    {
      if(pars)
	std::visit([&](const auto& pars)
	{
	  pars.smear(out,in,dirs);},*pars);
      else
	CRASH("no parameter to determine how to smear");
    }
    
    /// Smear iteratively retainig all the stack
    void smear_whole_stack(std::vector<EoField<quad_su3>*>& out,
			   const EoField<quad_su3>& in,
			   const WhichDirs& dirs=allDirs) const
    {
      VERBOSITY_LV2_MASTER_PRINTF("sme_step 0, plaquette: %16.16lg\n",global_plaquette(*(out[0])));
      for(int i=1;i<=nlevels();i++)
	{
	  std::visit([&out=*out[i],
		      &in=*out[i-1],
		      &dirs](const auto& pars)
	  {
	    pars.smear_single_level(out,in,dirs);
	  },*pars);
	  VERBOSITY_LV2_MASTER_PRINTF("sme_step %d, plaquette: %16.16lg\n",i,global_plaquette(*(out[i])));
	}
    }
  };
}

#endif
