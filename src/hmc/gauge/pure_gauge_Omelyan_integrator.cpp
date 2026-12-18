#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include "base/vectors.hpp"
#include "geometry/geometry_lx.hpp"
#include "hmc/hmc.hpp"
#include "hmc/momenta/momenta_evolve.hpp"
#include "linalgs/linalgs.hpp"
#include "new_types/complex.hpp"
#include "new_types/su3.hpp"
#include "operations/gaugeconf.hpp"
#include "routines/ios.hpp"
#include "threads/threads.hpp"

#include "gluonic_action.hpp"
#include "gluonic_force.hpp"

#include "pure_gauge_Omelyan_integrator.hpp"

//#define DEBUG

#ifdef DEBUG
namespace nissa
{
  double pure_gauge_action(quad_su3 *conf,theory_pars_t &theory_pars,pure_gauge_evol_pars_t &evol_pars,quad_su3 *H,su3 **phi,su3 **pi);
}
#endif

namespace nissa
{
  // Evolve momenta according to the pure gauge force
  // calculate H=H-F*dt to evolve link momenta
  // i.e calculate v(t+dt)=v(t)+a*dt
  void evolve_momenta_with_pure_gauge_force(LxField<quad_su3>& H,
					    const LxField<quad_su3>& conf,
					    const theory_pars_t& theory_pars,
					    const double& dt,
					    LxField<quad_su3>& F,
					    ForceStatistics* statistics)
  {
    VERBOSITY_LV2_MASTER_PRINTF("Evolving momenta with pure gauge force, dt=%lg\n",dt);
    
    const double start=statistics?take_time():0;
    compute_gluonic_force_lx_conf(F,conf,theory_pars);
    if(statistics)
      statistics->addComputingNorm(F,start);
    
    //evolve
    evolve_lx_momenta_with_force(H,F,dt);
  }
  
  // Hessian-free gauge kick, eq (18) of Schaefers et al., arXiv:2403.10370v2
  // For the fourth-order central kick, displacement=h*h/24 and dt=2*h/3
  void evolve_momenta_with_displaced_gauge_force(LxField<quad_su3>& H,
						 const LxField<quad_su3>& conf,
						 const theory_pars_t& theory_pars,
						 const double displacement,
						 const double dt,
						 LxField<quad_su3>& F,
						 ForceStatistics* statistics)
  {
    LxField<quad_su3> displaced("displaced_gauge_conf",WITH_HALO_EDGES);
    
    const double start=statistics?take_time():0;
    
    // Freeze the force at U and construct U_star=exp(displacement*F(U))*U
    // F is projected and anti-Hermitian; conf is retained throughout the kick
    compute_gluonic_force_lx_conf(F,conf,theory_pars);
    displace_lx_conf_with_force(displaced,conf,F,displacement);
    
    // The original force is no longer needed, so reuse its workspace for F(U_star)
    compute_gluonic_force_lx_conf(F,displaced,theory_pars);
    
    // Count one applied kick, timing both force evaluations and the displacement
    // The reported norm belongs to F(U_star), which actually updates the momenta
    if(statistics)
      statistics->addComputingNorm(F,start);
    
    // Apply the displaced force to the real momenta at the original links
    evolve_lx_momenta_with_force(H,F,dt);
  }
  
  //integrator for pure gauge
  void Omelyan_pure_gauge_evolver(quad_su3* H,quad_su3* conf,theory_pars_t* theory_pars,pure_gauge_evol_pars_t* simul)
  {
    CRASH("reimplement");
    
    // //macro step or micro step
    // double dt=simul->traj_length/simul->nmd_steps,dth=dt/2,ldt=dt*omelyan_lambda,l2dt=2*omelyan_lambda*dt,uml2dt=(1-2*omelyan_lambda)*dt;
    // int nsteps=simul->nmd_steps;
    
    // quad_su3 *F=nissa_malloc("F",locVol,quad_su3);
    
    // //first evolve for momenta
    // evolve_momenta_with_pure_gauge_force(H,conf,theory_pars,ldt,F);
    
    // //         Main loop
    // for(int istep=0;istep<nsteps;istep++)
    //   {
    // 	VERBOSITY_LV1_MASTER_PRINTF("Omelyan pure gauge step %d/%d\n",istep+1,nsteps);
	
    // 	//decide if last step is final or not
    // 	double last_dt=(istep==(nsteps-1)) ? ldt : l2dt;
	
    // 	evolve_lx_conf_with_momenta(conf,H,dth);
    // 	evolve_momenta_with_pure_gauge_force(H,conf,theory_pars,uml2dt,F);
	
    // 	evolve_lx_conf_with_momenta(conf,H,dth);
    // 	evolve_momenta_with_pure_gauge_force(H,conf,theory_pars,last_dt,F);
	
    // 	//normalize the configuration
    // 	unitarize_lx_conf_maximal_trace_projecting(conf);
    //   }
    
    // nissa_free(F);
  }
}
