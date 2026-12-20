#ifdef HAVE_CONFIG_H
 #include "config.hpp"
#endif

#include "base/random.hpp"
#include "base/vectors.hpp"
#include "geometry/geometry_eo.hpp"
#include "linalgs/linalgs.hpp"
#include "new_types/rat_approx.hpp"
#include "new_types/su3_op.hpp"
#include "operations/remez/remez_algorithm.hpp"
#include "routines/ios.hpp"
#include "threads/threads.hpp"

namespace nissa
{
  //generate momenta using guassian hermitean matrix generator
  void generate_hmc_momenta(EoField<quad_su3>& H)
  {
    using Coefficients=double[NDIM][8];
    const auto drawer=field_rng_stream.getDrawer<Coefficients>();
    for(int par=0;par<2;par++)
      {
	PAR(0,locVolh,
	    CAPTURE(par,
		    TO_WRITE(H),
		    drawer),
	    ieo,
	    {
              Coefficients coefficients;
              auto localDrawer=drawer;
              localDrawer.fillLocSite(coefficients,loclx_of_loceo[par][ieo]);
              for(int mu=0;mu<NDIM;mu++)
                {
                  for(int pair=0;pair<4;pair++)
                    {
                      complex noise={coefficients[mu][2*pair],coefficients[mu][2*pair+1]};
                      BoxMullerTransform(noise,{0.0,0.0},{M_SQRT1_2,M_SQRT1_2});
                      coefficients[mu][2*pair]=noise[RE];
                      coefficients[mu][2*pair+1]=noise[IM];
                    }
                  herm_from_gauss_coefficients(H[par][ieo][mu],coefficients[mu]);
                }
	    });
      }
    
  }
  
  //similar for lx
  void generate_hmc_momenta(quad_su3* H)
  {
    CRASH("Reimplement");
    
    // NISSA_PARALLEL_LOOP(ivol,0,locVol)
    //   for(int mu=0;mu<NDIM;mu++)
    // 	herm_put_to_gauss(H[ivol][mu],&(loc_rnd_gen[ivol]),1);
    // NISSA_PARALLEL_LOOP_END;
    
    // set_borders_invalid(H);
  }
}
