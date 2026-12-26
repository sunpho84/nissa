#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include "hmc/gauge/pure_gauge_Omelyan_integrator.hpp"
#include "hmc/hmc.hpp"
#include "hmc/momenta/momenta_evolve.hpp"
#include "hmc/multipseudo/theory_action.hpp"
#include "hmc/theory_pars.hpp"

#include "operations/gaugeconf.hpp"

#include "quark_force.hpp"

#define TOPO_MICRO 0
#define TOPO_MACRO 1

#define TOPO_EVOLUTION TOPO_MACRO

namespace nissa
{
  //evolve the momenta with topological force
  void evolve_lx_momenta_with_topological_force(LxField<quad_su3>& H,
						LxField<quad_su3>& conf,
						const topotential_pars_t& topars,
						const double& dt,
						LxField<quad_su3>& ext_F)
  {
    CRASH("reimplement");
    
    // VERBOSITY_LV2_MASTER_PRINTF("Evolving lx momenta with topological force, dt=%lg\n",dt);
    
    // //allocate force and compute it
    // quad_su3 *F=(ext_F==NULL)?nissa_malloc("F",locVol,quad_su3):ext_F;
    // compute_topological_force_lx_conf(F,conf,topars);
    
    // //evolve
    // evolve_lx_momenta_with_force(H,F,dt);
    // if(ext_F==NULL) nissa_free(F);
  }
  
  //eo wrapper
  void evolve_eo_momenta_with_topological_force(EoField<quad_su3>& eo_H,
						EoField<quad_su3>& eo_conf,
						topotential_pars_t& topars,
						const double& dt)
  {
    CRASH("reimplement");
    
    // VERBOSITY_LV2_MASTER_PRINTF("Evolving e/o momenta with topological force, dt=%lg\n",dt);
    
    // //reorder
    // quad_su3 *lx_conf=nissa_malloc("lx_conf",locVol+bord_vol+edge_vol,quad_su3);
    // quad_su3 *lx_H=nissa_malloc("lx_H",locVol,quad_su3);
    // paste_eo_parts_into_lx_vector(lx_conf,eo_conf);
    // paste_eo_parts_into_lx_vector(lx_H,eo_H);
    
    // evolve_lx_momenta_with_topological_force(lx_H,lx_conf,topars,dt,NULL);
    
    // split_lx_vector_into_eo_parts(eo_H,lx_H);
    // nissa_free(lx_H);
    // nissa_free(lx_conf);
  }
  
  //evolve the configuration according to pure gauge - note that there is a similar routine in "pure_gage"
  void Omelyan_pure_gauge_evolver_lx_conf(LxField<quad_su3>& H,
					  LxField<quad_su3>& lx_conf,
					  const theory_pars_t& theory_pars,
					  const hmc_evol_pars_t& simul,
					  ForceStatistics* statistics)
  {
    //macro step or micro step
    const double dt=simul.traj_length/simul.nmd_steps/simul.ngauge_substeps/2,
      dth=dt/2,ldt=dt*omelyan_lambda,l2dt=2*omelyan_lambda*dt,uml2dt=(1-2*omelyan_lambda)*dt;
    const int nsteps=simul.ngauge_substeps;
    LxField<quad_su3> aux_F("aux_F");
    
    const topotential_pars_t& topars=
      theory_pars.topotential_pars;
    
    //     Compute H(t+lambda*dt) i.e. v1=v(t)+a[r(t)]*lambda*dt (first half step)
    evolve_momenta_with_pure_gauge_force(H,lx_conf,theory_pars,ldt,aux_F,statistics);
    if(topars.flag and TOPO_EVOLUTION==TOPO_MICRO)
      evolve_lx_momenta_with_topological_force(H,lx_conf,topars,ldt,aux_F);
    
    //         Main loop
    for(int istep=0;istep<nsteps;istep++)
      {
	VERBOSITY_LV1_MASTER_PRINTF(" Omelyan gauge micro-step %d/%d\n",istep+1,nsteps);
	
	//decide if last step is final or not
	const double last_dt=
	  (istep==(nsteps-1))?
	  ldt:
	  l2dt;
	
	//     Compute U(t+dt/2) i.e. r1=r(t)+v1*dt/2
	evolve_lx_conf_with_momenta(lx_conf,H,dth);
	//     Compute H(t+(1-2*lambda)*dt) i.e. v2=v1+a[r1]*(1-2*lambda)*dt
	evolve_momenta_with_pure_gauge_force(H,lx_conf,theory_pars,uml2dt,aux_F,statistics);
	if(topars.flag and TOPO_EVOLUTION==TOPO_MICRO)
	  evolve_lx_momenta_with_topological_force(H,lx_conf,topars,uml2dt,aux_F);
	//     Compute U(t+dt/2) i.e. r(t+dt)=r1+v2*dt/2
	evolve_lx_conf_with_momenta(lx_conf,H,dth);
	//     Compute H(t+dt) i.e. v(t+dt)=v2+a[r(t+dt)]*lambda*dt (at last step) or *2*lambda*dt
	evolve_momenta_with_pure_gauge_force(H,lx_conf,theory_pars,last_dt,aux_F,statistics);
	if(topars.flag and TOPO_EVOLUTION==TOPO_MICRO)
	  evolve_lx_momenta_with_topological_force(H,lx_conf,topars,last_dt,aux_F);
	
	//normalize the configuration
	//unitarize_lx_conf_maximal_trace_projecting(lx_conf);
      }
  }
  
  //wrapper
  void Omelyan_pure_gauge_evolver_eo_conf(EoField<quad_su3>& H_eo,
					  EoField<quad_su3>& conf_eo,
					  theory_pars_t& theory_pars,
					  hmc_evol_pars_t& simul,
					  ForceStatistics* statistics)
  {
    LxField<quad_su3> H_lx("H_lx");
    LxField<quad_su3> conf_lx("conf_lx",WITH_HALO_EDGES);
    
    paste_eo_parts_into_lx_vector(H_lx,H_eo);
    paste_eo_parts_into_lx_vector(conf_lx,conf_eo);
    
    Omelyan_pure_gauge_evolver_lx_conf(H_lx,conf_lx,theory_pars,simul,statistics);
    
    split_lx_vector_into_eo_parts(H_eo,H_lx);
    split_lx_vector_into_eo_parts(conf_eo,conf_lx);
  }
  
  /////////////////////////////////////// QUARK E/O PART ////////////////////////////////////////////////
  
  /// Compute the quark force and record its diagnostics when requested
  void compute_md_quark_force(EoField<quad_su3>& F,
                              EoField<quad_su3>& conf,
                              std::vector<std::vector<pseudofermion_t>>& pf,
                              theory_pars_t& theory_pars,
                              hmc_evol_pars_t& simul_pars,
                              std::vector<rat_approx_t>& rat_appr,
                              ForceDiagnostics* diagnostics)
  {
    auto* statistics=diagnostics?&diagnostics->fermion:nullptr;
    const double start=statistics?take_time():0;
    compute_quark_force(F,conf,pf,theory_pars,rat_appr,simul_pars.md_residue,simul_pars.single_precision_force);
    if(statistics)
      {
        statistics->addComputingNorm(F,start);
        diagnostics->pair();
      }
  }
  
  void evolve_momenta_with_displaced_quark_force(EoField<quad_su3>& H,
                                                 EoField<quad_su3>& conf,
                                                 std::vector<std::vector<pseudofermion_t>>& pf,
                                                 theory_pars_t& theory_pars,
                                                 hmc_evol_pars_t& simul_pars,
                                                 std::vector<rat_approx_t>& rat_appr,
                                                 const double displacement,
                                                 const double dt,
                                                 ForceDiagnostics* diagnostics)
  {
    EoField<quad_su3> F("displaced_quark_force");
    EoField<quad_su3> displaced("displaced_quark_conf",WITH_HALO_EDGES);
    
    auto* statistics=diagnostics?&diagnostics->fermion:nullptr;
    const double start=statistics?take_time():0;
    // Freeze the direction F(U), then reuse F to hold F(U_star)
    // U_star=exp(displacement*F(U))*U, while conf and pseudofermions are retained
    compute_md_quark_force(F,conf,pf,theory_pars,simul_pars,rat_appr,nullptr);
    displace_eo_conf_with_force(displaced,conf,F,displacement);
    compute_md_quark_force(F,displaced,pf,theory_pars,simul_pars,rat_appr,nullptr);
    if(statistics)
      {
        statistics->addComputingNorm(F,start);
        diagnostics->pair();
      }
    
    evolve_eo_momenta_with_force(H,F,dt);
  }
  
  // Evolve momenta according to the rooted staggered force
  void evolve_momenta_with_quark_force(EoField<quad_su3>& H,
				       EoField<quad_su3>& conf,
				       std::vector<std::vector<pseudofermion_t>>& pf,
				       theory_pars_t& theory_pars,
				       hmc_evol_pars_t& simul_pars,
				       std::vector<rat_approx_t>& rat_appr,
				       const double& dt,
				       ForceDiagnostics* diagnostics)
  {
    VERBOSITY_LV2_MASTER_PRINTF("Evolving momenta with quark force, dt=%lg\n",dt);
    
    EoField<quad_su3> F("F");
    compute_md_quark_force(F,conf,pf,theory_pars,simul_pars,rat_appr,diagnostics);
    
    //#define DEBUG_FORCE
    
#ifdef DEBUG_FORCE
    int par=0,ieo=1,mu=1;
    double eps=1e-5;
    
    //store initial link
    su3 sto;
    su3_copy(sto,conf[par][ieo][mu]);
    
    //allocate smeared conf
    EoField<quad_su3> sme_conf("sme_conf",WITH_HALO_EDGES);
    
    //compute action before
    theory_pars.fsmear_pars.smear(sme_conf,conf);
    const double act_ori=
      compute_quark_action(sme_conf,theory_pars.backfield,pf,theory_pars.quarks,simul_pars,rat_appr);
    
    //store derivative
    su3 nu_plus,nu_minus;
    su3_put_to_zero(nu_plus);
    su3_put_to_zero(nu_minus);
    
    for(int igen=0;igen<NCOL*NCOL-1;igen++)
      {
	//prepare increment and change
	su3 ba;
	su3_prod_double(ba,gell_mann_matr[igen],eps/2);
	
	su3 exp_mod;
	safe_hermitian_exact_i_exponentiate(exp_mod,ba);
	
	//change -, compute action
	unsafe_su3_dag_prod_su3(conf[par][ieo][mu],exp_mod,sto);
	theory_pars.fsmear_pars.smear(sme_conf,conf);
	const double act_minus=
	  compute_quark_action(sme_conf,theory_pars.backfield,pf,theory_pars.quarks,simul_pars,rat_appr);
	
	//change +, compute action
	unsafe_su3_prod_su3(conf[par][ieo][mu],exp_mod,sto);
	theory_pars.fsmear_pars.smear(sme_conf,conf);
	const double act_plus=
	  compute_quark_action(sme_conf,theory_pars.backfield,pf,theory_pars.quarks,simul_pars,rat_appr);
	
	//set back everything
	su3_copy(conf[par][ieo][mu],sto);
	
	//printf("plus: %+016.016le, ori: %+016.016le, minus: %+016.016le, eps: %lg\n",act_plus,act_ori,act_minus,eps);
	double gr_plus=-(act_plus-act_ori)/eps;
	double gr_minus=-(act_ori-act_minus)/eps;
	su3_summ_the_prod_idouble(nu_plus,gell_mann_matr[igen],gr_plus);
	su3_summ_the_prod_idouble(nu_minus,gell_mann_matr[igen],gr_minus);
      }
    
    //take the average
    su3 nu;
    su3_summ(nu,nu_plus,nu_minus);
    su3_prodassign_double(nu,0.5);
    
    MASTER_PRINTF("checking quark force\n");
    MASTER_PRINTF("an\n");
    su3_print(F[par][ieo][mu]);
    MASTER_PRINTF("nu\n");
    su3_print(nu);
    // MASTER_PRINTF("nu_plus\n");
    // su3_print(nu_plus);
    // MASTER_PRINTF("nu_minus\n");
    // su3_print(nu_minus);
    //crash("anna");
#endif
    
    evolve_eo_momenta_with_force(H,F,dt);
  }
  
  ////////////////////////////////////// MACRO OMELYAN ////////////////////////////////////////////////
  
  /// Steps per trajectory or per half-step of the parent, for a fermion level
  int level_steps(const hmc_evol_pars_t& settings,
		  const int level)
  {
    const int steps=
      (level==0)?settings.nmd_steps:settings.nested_steps[level-1];
    
    if(steps<=0)
      CRASH("Fermion level %d needs a positive number of steps, received %d",level,steps);
    
    return steps;
  }
  
  /// Check that each determinant factor sits on an existing level, and mark the levels having one
  std::vector<bool> occupied_levels(const theory_pars_t& theory,
				    const hmc_evol_pars_t& settings)
  {
    std::vector<bool> occupied(settings.nlevels(),false);
    for(const FermionFactor& factor : fermion_factors(theory))
      {
	if(factor.level<0 or factor.level>=settings.nlevels())
	  CRASH("Determinant factor of flavour %d is on timescale %d, but NSteps lists %d fermion levels",
		factor.flavour,factor.level,settings.nlevels());
	
	occupied[factor.level]=true;
      }
    
    return occupied;
  }
  
  void Omelyan_integrator(EoField<quad_su3>& H,
			  EoField<quad_su3>& conf,
			  std::vector<std::vector<pseudofermion_t>>& pf,
			  theory_pars_t& theory_pars,
			  hmc_evol_pars_t& simul_pars,
			  std::vector<rat_approx_t>& rat_appr,
			  ForceDiagnostics* diagnostics)
  {
    int nsteps=simul_pars.nmd_steps;
    if(nsteps)
      {
	//macro step or micro step
	double dt=simul_pars.traj_length/simul_pars.nmd_steps,
	  ldt=dt*omelyan_lambda,l2dt=2*omelyan_lambda*dt,uml2dt=(1-2*omelyan_lambda)*dt;
	topotential_pars_t tp=theory_pars.topotential_pars;
	
	//     Compute H(t+lambda*dt) i.e. v1=v(t)+a[r(t)]*lambda*dt (first half step)
	evolve_momenta_with_quark_force(H,conf,pf,theory_pars,simul_pars,rat_appr,ldt,diagnostics);
	if(tp.flag and TOPO_EVOLUTION==TOPO_MACRO) evolve_eo_momenta_with_topological_force(H,conf,tp,ldt);
	
	//         Main loop
	for(int istep=0;istep<nsteps;istep++)
	  {
	    VERBOSITY_LV1_MASTER_PRINTF("Omelyan macro-step %d/%d\n",istep+1,nsteps);
	    
	    //decide if last step is final or not
	    double last_dt=(istep==(nsteps-1)) ? ldt : l2dt;
	    
	    Omelyan_pure_gauge_evolver_eo_conf(H,conf,theory_pars,simul_pars,diagnostics?&diagnostics->gauge:nullptr);
	    evolve_momenta_with_quark_force(H,conf,pf,theory_pars,simul_pars,rat_appr,uml2dt,diagnostics);
	    if(tp.flag and TOPO_EVOLUTION==TOPO_MACRO) evolve_eo_momenta_with_topological_force(H,conf,tp,uml2dt);
	    
	    Omelyan_pure_gauge_evolver_eo_conf(H,conf,theory_pars,simul_pars,diagnostics?&diagnostics->gauge:nullptr);
	    evolve_momenta_with_quark_force(H,conf,pf,theory_pars,simul_pars,rat_appr,last_dt,diagnostics);
	    if(tp.flag and TOPO_EVOLUTION==TOPO_MACRO) evolve_eo_momenta_with_topological_force(H,conf,tp,last_dt);
	  }
	
	//normalize the configuration
	unitarize_eo_conf_maximal_trace_projecting(conf);
      }
  }
  
  // Hessian-free force-gradient scheme of K. Schaefers, J. Finkenrath,
  // M. Guenther and F. Knechtli, Comput. Phys. Commun. 309 (2025) 109478
  // https://arxiv.org/abs/2403.10370v2, eqs (17)-(18)
  // Each substep is kick(h/6), drift(h/2), displaced kick(2*h/3),
  // drift(h/2), kick(h/6), with temporary links exp(h*h*F/24)*U
  // Here the drift is kinetic evolution and F is the gauge force
  void hessian_free_gauge_evolver(EoField<quad_su3>& H,
                                  EoField<quad_su3>& conf,
                                  const theory_pars_t& theory,
                                  const hmc_evol_pars_t& settings,
                                  const bool first,
                                  const bool last,
                                  ForceStatistics* statistics)
  {
    LxField<quad_su3> momenta("HF momenta");
    LxField<quad_su3> links("HF links",WITH_HALO_EDGES);
    LxField<quad_su3> force("HF gauge force");
    paste_eo_parts_into_lx_vector(momenta,H);
    paste_eo_parts_into_lx_vector(links,conf);
    const int steps=settings.ngauge_substeps;
    
    // Integrate kinetic plus gauge action for half an outer step
    const double h=
      settings.traj_length/settings.nmd_steps/(2*steps);
    
    // Previous calls already supplied the initial kick by merging it at their endpoint
    if(first)
      evolve_momenta_with_pure_gauge_force(momenta,links,theory,h/6,force,statistics);
    
    for(int step=0;step<steps;step++)
      {
        evolve_lx_conf_with_momenta(links,momenta,h/2);
        evolve_momenta_with_displaced_gauge_force(momenta,links,theory,h*h/24,2*h/3,force,statistics);
        evolve_lx_conf_with_momenta(links,momenta,h/2);
        
        // Merge the next initial kick here, including across fermion kicks
        // Those kicks depend only on links and commute with this gauge kick
        const double kick=
          (last and step==(steps-1))?h/6:h/3;
        evolve_momenta_with_pure_gauge_force(momenta,links,theory,kick,force,statistics);
      }
    
    split_lx_vector_into_eo_parts(H,momenta);
    split_lx_vector_into_eo_parts(conf,links);
  }
  
  // Apply the same fourth-order composition to S_f and T+S_g
  // Since {S_g,S_f}=0, the outer force-gradient uses only the fermion force
  // Both levels must be fourth order at fixed NSubSteps
  void hessian_free_integrator(EoField<quad_su3>& H,
                               EoField<quad_su3>& conf,
                               std::vector<std::vector<pseudofermion_t>>& pf,
                               theory_pars_t& theory,
                               hmc_evol_pars_t& settings,
                               std::vector<rat_approx_t>& poles,
                               ForceDiagnostics* diagnostics)
  {
    if(theory.topotential_pars.flag)
      CRASH("Topological force is not implemented for HessianFree integration");
    
    if(settings.nmd_steps>0)
      {
        if(settings.ngauge_substeps<=0)
          CRASH("HessianFree requires positive NSubSteps");
	
        const double h=settings.traj_length/settings.nmd_steps;
        auto* gauge=diagnostics?&diagnostics->gauge:nullptr;
        evolve_momenta_with_quark_force(H,conf,pf,theory,settings,poles,h/6,diagnostics);
        
        for(int step=0;step<settings.nmd_steps;step++)
          {
            VERBOSITY_LV1_MASTER_PRINTF("HessianFree macro-step %d/%d\n",step+1,settings.nmd_steps);
            hessian_free_gauge_evolver(H,conf,theory,settings,step==0,false,gauge);
            
            // Approximate the directional force derivative with a frozen displacement
            // Pseudofermions stay fixed; only temporary links enter this force evaluation
            evolve_momenta_with_displaced_quark_force(H,conf,pf,theory,settings,poles,h*h/24,2*h/3,diagnostics);
            hessian_free_gauge_evolver(H,conf,theory,settings,false,step==settings.nmd_steps-1,gauge);
            
            // Merge adjacent fermion endpoint kicks
            const double kick=
              (step==(settings.nmd_steps-1))?h/6:h/3;
            evolve_momenta_with_quark_force(H,conf,pf,theory,settings,poles,kick,diagnostics);
          }
        
        unitarize_eo_conf_maximal_trace_projecting(conf);
      }
  }
}
