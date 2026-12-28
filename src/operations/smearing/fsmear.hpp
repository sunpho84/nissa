#ifndef _FSMEAR_HPP
#define _FSMEAR_HPP

#include <variant>
#include <memory>
#include <optional>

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
	return std::visit([&full](const auto& pars)
      {
	return pars.get_str(full);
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
	std::visit([&out,
		    &dirs,
		    &in](const auto& pars)
	{
	  pars.smear(out,in,dirs);
	},*pars);
      else
	out=in;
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

  /// Own the outer smearing recurrence and the retained HEX decorations
  struct FsmearStack
  {
    /// Settings used to construct the stack
    fsmear_pars_t pars;
    
    /// Borrowed original gauge configuration, which must outlive the stack
    EoField<quad_su3>& original;
    
    /// Owned gauge configurations after each outer iteration
    std::vector<std::unique_ptr<EoField<quad_su3>>> configurations;
    
    /// Internal decorations retained for every HEX iteration
    std::vector<std::unique_ptr<HexSmearLevel>> hexLevels;
    
    /// Construct the forward recurrence from the original gauge configuration
    FsmearStack(const fsmear_pars_t& pars,
                EoField<quad_su3>& original) :
      pars{pars},
      original{original}
    {
      if(pars.nlevels()<0)
        CRASH("Negative fermionic smearing level count");
      
      for(int i=0;i<pars.nlevels();i++)
        {
          auto out=std::make_unique<EoField<quad_su3>>("fsmear_level",WITH_HALO_EDGES);
          EoField<quad_su3>& in=final_conf();
          std::visit([&](const auto& settings)
          {
            using Settings=std::decay_t<decltype(settings)>;
            
            if constexpr(std::is_same_v<Settings,hex_pars_t>)
              {
                auto level=std::make_unique<HexSmearLevel>(settings.alpha1,settings.alpha2,settings.alpha3);
                LxField<quad_su3> inLx("fsmear_in");
                LxField<quad_su3> outLx("fsmear_out");
                paste_eo_parts_into_lx_vector(inLx,in);
                level->smear(inLx);
                level->copy_output(outLx);
                split_lx_vector_into_eo_parts(*out,outLx);
                hexLevels.push_back(std::move(level));
              }
            else
              settings.smear_single_level(*out,in);
          },*pars.pars);
          configurations.push_back(std::move(out));
        }
    }
    
    /// Return the last configuration, or the original for an identity map
    EoField<quad_su3>& final_conf()
    {
      if(configurations.empty())
        return original;
      else
        return *configurations.back();
    }
    
    /// Reverse all outer iterations before the final link multiplication and projection
    void remap(EoField<quad_su3>& force)
    {
      if(not hexLevels.empty())
        {
          LxField<quad_su3> forceLx("fsmear_force");
          paste_eo_parts_into_lx_vector(forceLx,force);
          for(int i=static_cast<int>(hexLevels.size())-1;i>=0;i--)
            hexLevels[i]->remap(forceLx);
          split_lx_vector_into_eo_parts(force,forceLx);
        }
      else if(not configurations.empty())
        {
          const auto& settings=std::get<stout_pars_t>(*pars.pars);
          for(int i=static_cast<int>(configurations.size())-1;i>=0;i--)
            stouted_force_remap_step(force,i==0?original:*configurations[i-1],settings.rho);
        }
    }
  };
}

#endif
