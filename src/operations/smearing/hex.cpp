#ifdef HAVE_CONFIG_H
# include <config.hpp>
#endif

#include "hex.hpp"
#include "new_types/su3_op.hpp"

namespace nissa
{
  /// Exchange the edges needed by the next decoration stage
  void hex_update_edges(LxField<su3>* links,
                         const int count)
  {
    for(int i=0;i<count;i++)
      links[i].updateEdges();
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
}
