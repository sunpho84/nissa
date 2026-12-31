/*
  This program can be used to generate gauge configurations according
  to the rooted-staggered action or rooted-twisted-clover in presence
  of electromagnetic fields and/or imaginary chemical potentials.
*/

#include <math.h>
#include <iomanip>

#include <nissa.hpp>
#include "hmc/multipseudo/md_reversibility.hpp"
#include "driver.hpp"

using namespace nissa;

double *top_meas_time;

//new and old conf
CUDA_MANAGED EoField<quad_su3>* new_conf;
CUDA_MANAGED EoField<quad_su3>* conf;

//all infos
driver_t *drv;
std::vector<rat_approx_t> rat_appr;

bool reversibility_check_in_progress=false;

//traj
double init_time,max_traj_time=0;

/// Longest time of the measurements after a trajectory, carried by the configuration, so that a job
/// knows their cost before an expensive one falls due
double max_meas_time=0;
int ntraj_prod;
int itraj;
int conf_created;
int stored_last_conf=0;

/// Running file, preventing a second instance from running in the same directory
RunningFile runningFile;

//write a conf adding info
int nwrite_conf=0;
double write_conf_time=0;

void write_conf(const std::string& path,
		const EoField<quad_su3>& conf)
{
  START_TIMING(write_conf_time,nwrite_conf);
  
  //messages
  ILDG_message mess;
  ILDG_message_init_to_last(&mess);
  char text[1024];
  
  //traj id
  snprintf(text,1024,"%d",itraj);
  ILDG_string_message_append_to_last(&mess,"MD_traj",text);
  
  // Effective integration count and unfinished adaptation block
  const std::string tuning_data=
    drv->hmc_evol_pars.step_tuning.state(drv->hmc_evol_pars);
  ILDG_string_message_append_to_last(&mess,"StepTuning",tuning_data.c_str());
  
  //theory and evolution parameters
  ILDG_string_message_append_to_last(&mess,"InputPars",("\n"+drv->get_str()).c_str());
  
  //rational approximation
  {
    char *appr_data=NULL;
    int appr_data_length;
    convert_rat_approx(appr_data,appr_data_length,rat_appr);
    ILDG_bin_message_append_to_last(&mess,"RAT_approx",appr_data,appr_data_length);
    nissa_free(appr_data);
    
    // Shifted functions of Hasenbusch factors, in a separate record keeping RAT_approx readable
    const std::string shifts=rat_approx_shifts_str(rat_appr);
    if(not shifts.empty())
      ILDG_string_message_append_to_last(&mess,"RAT_approx_shifts",shifts.c_str());
  }
  
  //#ifndef REPRODUCIBLE_RUN
  //skip 10 random numbers
  //for(int iskip=0;iskip<10;iskip++) uniformDouble(scalar_rng);
  //#endif
  
  //topology history
  if(drv->sea_theory().topotential_pars.flag==2)
    drv->sea_theory().topotential_pars.grid.append_to_message_with_name(mess,"TopoGrid");
  
  // Longest measurement time, giving the next job its time budget
  ILDG_string_message_append_to_last(&mess,"MeasurementTime",combine("%.6f",max_meas_time).c_str());
  
  //scalar_rng status
  const std::string rngState=random_generators_state();
  ILDG_string_message_append_to_last(&mess,"RND_gen_status",rngState.c_str());
  
  //write the conf
  paste_eo_parts_and_write_ildg_gauge_conf(path,conf,&mess);
  
  //free messages
  ILDG_message_free_all(&mess);
  
  //mark time
  STOP_TIMING(write_conf_time);
  
  //save the potential if needed
  if(drv->sea_theory().topotential_pars.flag==2)
    save_topodynamical_potential(drv->sea_theory().topotential_pars);
}

//read conf
int nread_conf=0;
double read_conf_time=0;
std::string rnd_gen_mess;

/// Read a configuration, with its messages
///
/// requireChecksum refuses a corrupted file: set when restarting a run, which would otherwise
/// continue silently from it, and unset for analysed files written by other suites
void read_conf(EoField<quad_su3>& conf,
	       const char *path,
	       const bool requireChecksum)
{
  START_TIMING(read_conf_time,nread_conf);
  
  MASTER_PRINTF("Reading conf from file: %s\n",path);
  
  //init messages
  ILDG_message mess;
  ILDG_message_init_to_last(&mess);
  
  //read the conf
  read_ildg_gauge_conf_and_split_into_eo_parts(conf,path,&mess,requireChecksum);
  
  //scan messages, applying the shifts of the rational approximations after reading them
  std::string ratApproxShifts;
  for(ILDG_message *cur_mess=&mess;cur_mess->is_last==false;cur_mess=cur_mess->next)
    {
      if(strcasecmp(cur_mess->name,"RAT_approx_shifts")==0)
	ratApproxShifts=cur_mess->data;
      
      if(strcasecmp(cur_mess->name,"MD_traj")==0) sscanf(cur_mess->data,"%d",&itraj);
      if(strcasecmp(cur_mess->name,"MeasurementTime")==0) sscanf(cur_mess->data,"%lg",&max_meas_time);
      if(scalar_rng_inited==0 and strcasecmp(cur_mess->name,"RND_gen_status")==0) rnd_gen_mess=cur_mess->data;
      if(drv->sea_theory().topotential_pars.flag==2 and strcasecmp(cur_mess->name,"TopoGrid")==0)
	drv->sea_theory().topotential_pars.grid.convert_from_message(*cur_mess);
      
      if(drv->run_mode==driver_t::EVOLUTION_MODE and strcasecmp(cur_mess->name,"StepTuning")==0)
        {
          // Changed input counts are a deliberate restart of the tuning
          auto& settings=drv->hmc_evol_pars;
          if(not settings.step_tuning.restore(settings,cur_mess->data))
            MASTER_PRINTF("Stored step counts not restored: they were tuned from different input counts, using %s\n",
                          StepTuning::counts_str(settings).c_str());
        }
      
      //check for rational approximation
      if(strcasecmp(cur_mess->name,"RAT_approx")==0)
	{
	  VERBOSITY_LV1_MASTER_PRINTF("Rational approximation found in the configuration\n");
	  rat_appr=convert_rat_approx(cur_mess->data,cur_mess->data_length);
	}
    }
  
  if(not ratApproxShifts.empty())
    set_rat_approx_shifts(rat_appr,ratApproxShifts);
  
  //load metapotential if needed and possible
  if(drv->sea_theory().topotential_pars.flag==2)
    load_topodynamical_potential(drv->sea_theory().topotential_pars,false);
  
  ILDG_message_free_all(&mess);
  
  //mark time
  STOP_TIMING(read_conf_time);
}

//central random generator initializer
void init_rnd_gen()
{
  //if seed_new file found, load it
  const char seed_new_path[]="seed_new";
  if(fileExists(seed_new_path))
    {
      if(rnd_gen_mess=="") MASTER_PRINTF("Ignoring loaded rnd_gen status\n");
      rnd_gen_mess="";
      
      open_input(seed_new_path);
      
      //read the seed
      read_int(&drv->seed);
      
      //initialize
      MASTER_PRINTF("Overriding with seed from file %s\n",seed_new_path);
      
      //close and destroy
      close_input();
      if(rank==0)
	{
	  int rc=system(combine("rm %s",seed_new_path).c_str());
	  if(rc!=0) CRASH("Unable to eliminate the file %s",seed_new_path);
	}
    }
  
  if(rnd_gen_mess.compare(0,6,"SITMO ")==0)
    start_random_generators(rnd_gen_mess);
  else
    {
      if(not rnd_gen_mess.empty())
        MASTER_PRINTF("Old RNG state found: starting Sitmo from input seed %d; the random sequence changes\n",drv->seed);
      else
        MASTER_PRINTF("Starting Sitmo from input seed %d\n",drv->seed);
      
      start_random_generators(drv->seed);
    }
}

//initialize the program in "production" mode
void init_program_to_run(start_conf_cond_t start_conf_cond)
{
  //initialize the sweepers
  int nflavs=drv->sea_theory().nflavs();
  if(nflavs==0) init_sweeper(drv->sea_theory().gauge_action_name);
  
  auto& settings=drv->hmc_evol_pars;
  settings.step_tuning.validate();
  settings.step_tuning.inputSteps=settings.nmd_steps;
  settings.step_tuning.inputNested=settings.nested_steps;
  settings.step_tuning.inputSubsteps=settings.ngauge_substeps;
  if(settings.step_tuning.levels and settings.step_tuning.until>0 and settings.diagnostics_force_each<=0)
    CRASH("TuneStepsLevels balances the levels on the energy violations measured with the force diagnostics, which need DiagnosticsForceEach>0");
  if(settings.step_tuning.levels and settings.step_tuning.until>0 and settings.hessian_free)
    CRASH("TuneStepsLevels measures the energy violation of the levels only with the Omelyan integrator");
  reversibility_check_in_progress=fileExists(settings.reversibility_check_data_path);
  
  // Load the running configuration and recover its random state normally
  if(fileExists(drv->conf_pars.path))
    {
      MASTER_PRINTF("File %s found, loading\n",drv->conf_pars.path.c_str());
      read_conf(*conf,drv->conf_pars.path.c_str(),true);
      conf_created=false;
      
      init_rnd_gen();
    }
  else
    {
      conf_created=true;
      
      //start the random generator using passed seed
      init_rnd_gen();
      
      //generate hot or cold conf
      if(start_conf_cond==HOT_START_COND)
	{
	  MASTER_PRINTF("File %s not found, generating hot conf\n",drv->conf_pars.path.c_str());
	  generate_hot_eo_conf(*conf);
	}
      else
	{
	  MASTER_PRINTF("File %s not found, generating cold conf\n",drv->conf_pars.path.c_str());
	  generate_cold_eo_conf(*conf);
	}
      
      //reset conf id
      itraj=0;
    }
}

//init the program in the "analysis" mode
void init_program_to_analyze()
{
  //start the random generator using passed seed
  init_rnd_gen();
  
  //we always append...
  conf_created=false;
  
  //check conf list
  if(drv->an_conf_list.size()==0) CRASH("no configuration has been specified in the analysis list, add:\n ConfList\t=\t{\"conf1\",\"conf2\",...} to the input file");
}

//initialize the simulation
void init_simulation(char *path)
{
  init_time=take_time();
  
  open_input(path);
  drv=new driver_t(input_global);
  parser_parse(drv);
  if(drv->theories.size()==0) CRASH("need to specify a theory");
  
  //geometry
  Coords _glbSize;
  _glbSize[0]=drv->T;
  _glbSize[1]=drv->LX;
  _glbSize[2]=drv->LY;
  _glbSize[3]=drv->LZ;
  set_glbSize(_glbSize);
  
  initGrid(0,0);
  
  top_meas_time=nissa_malloc("top_meas_time",drv->top_meas.size(),double);
  vector_reset(top_meas_time);
  
  ////////////////////////// allocate stuff ////////////////////////
  
  //allocate the conf
  conf=new EoField<quad_su3>("conf",WITH_HALO_EDGES);
  new_conf=new EoField<quad_su3>("new_conf",WITH_HALO_EDGES);
  
  //////////////////////// initialize stuff ////////////////////
  
  //initialize the theory_pars theory to simulate
  for(size_t itheory=0;itheory<drv->theories.size();itheory++)
    drv->theories[itheory].allocinit_backfield();
  
  //initialize sweeper to cool
  for(size_t i=0;i<drv->top_meas.size();i++)
    if(drv->top_meas[i].each and drv->top_meas[i].smoothPars.method==smooth_pars_t::COOLING)
      init_sweeper(drv->top_meas[i].smoothPars.cool.gauge_action);
  
  // Single instance per directory, in both modes, as they write the same measurement files
  const std::string runningPath=
    drv->conf_pars.path+".running";
  runningFile.updateTime=drv->running_update_time;
  runningFile.path=runningPath;
  if(fileExists(runningPath) and runningFile.isRecent())
    CRASH("Running file %s is recent: another instance is running here, remove the file if it is not",
	  runningPath.c_str());
  if(not runningFile.take(runningPath))
    CRASH("Unable to write the running file %s",runningPath.c_str());
  
  //init the program in "evolution" or "analysis" mode
  if(drv->run_mode==driver_t::EVOLUTION_MODE)
    {
#ifdef USE_EXTERNAL_SOLVER
      export_conf::setupTag="evolution";
#endif
      init_program_to_run(drv->conf_pars.start_cond);
    }
  else
    init_program_to_analyze();
  
  close_file(input_global);
}

//finalize everything
void close_simulation()
{
  MASTER_PRINTF("store: %d %d\n",stored_last_conf,ntraj_prod);
  if(!stored_last_conf and ntraj_prod>0) write_conf(drv->conf_pars.path,*conf);
  
  runningFile.release();
  
  //destroy topo pars
  nissa_free(top_meas_time);
  
  //deallocate backfield
  for(size_t itheory=0;itheory<drv->theories.size();itheory++)
    drv->theories[itheory].destroy_backfield();
  
  delete new_conf;
  delete conf;
  
  delete drv;
}

/// Apply the RHMC acceptance rule and install an accepted proposal
int test_rhmc_proposal(const double delta_action,
		       const bool skip_metropolis)
{
  MASTER_PRINTF("Diff action: %lg, ",delta_action);
  int accepted=metro_test(delta_action);
  if(skip_metropolis)
    {
      accepted=1;
      MASTER_PRINTF("(no test performed) ");
    }
  
  if(accepted)
    {
      MASTER_PRINTF("accepted.\n");
      *conf=*new_conf;
    }
  else
    MASTER_PRINTF("rejected.\n");
  
  return accepted;
}

//generate a new conf (or, keep old one)
int generate_new_conf(const int itraj,
		      std::string& staged_checkpoint_path)
{
  int acc;
  
  //if not quenched
  if(drv->sea_theory().nflavs()!=0 or drv->sea_theory().topotential_pars.flag!=0 or drv->force_unquenched)
    {
      auto& settings=drv->hmc_evol_pars;
      const int each=settings.check_reversibility_each;
      if(each>0 and (itraj+1)%each==0)
	staged_checkpoint_path=settings.reversibility_check_data_path+".tmp";
      
      ForceDiagnostics diagnostics;
      const double diff_act=
	multipseudo_rhmc_step(*new_conf,*conf,drv->sea_theory(),settings,rat_appr,itraj,false,staged_checkpoint_path,&diagnostics);
      acc=test_rhmc_proposal(diff_act,itraj<settings.skip_mtest_ntraj);
      
      const bool measured=
	diagnostics.fermion.samples>0;
      settings.step_tuning.update(settings,itraj+1,diff_act,measured?&diagnostics:nullptr,fermion_factors(drv->sea_theory()));
      
      //store the topological charge if needed
      drv->sea_theory().topotential_pars.store_if_needed(*conf,itraj);
    }
  else
    {
      //always new conf
      acc=true;
      
      LxField<quad_su3> lx_conf("lx_conf",WITH_HALO);
      paste_eo_parts_into_lx_vector(lx_conf,*conf);
      
      gauge_sweeper_t *sweeper=get_sweeper(drv->sea_theory().gauge_action_name);
      
      //number of hb sweeps
      for(int ihb_sweep=0;ihb_sweep<drv->quenched_evol_pars.nhb_sweeps;ihb_sweep++)
	heatbath_lx_conf(*lx_conf,sweeper,drv->sea_theory().beta,drv->quenched_evol_pars.nhb_hits);
      //numer of overrelax sweeps
      for(int iov_sweep=0;iov_sweep<drv->quenched_evol_pars.nov_sweeps;iov_sweep++)
	overrelax_lx_conf(lx_conf,sweeper,drv->quenched_evol_pars.nov_hits);
      
      split_lx_vector_into_eo_parts(*conf,lx_conf);
    }
  
  return acc;
}

void measure_gauge_obs_internal(FILE *file,
				const LxField<quad_su3>& conf,
				const gauge_obs_meas_pars_t& pars,
				const gauge_action_name_t& gauge_action_name)
{
  //plaq
  if(pars.meas_plaq)
    {
      double paths[2];
      if(gauge_action_name==WILSON_GAUGE_ACTION)
	global_plaquette_lx_conf(paths,conf);
      else
	global_plaquette_and_rectangles_lx_conf(paths,conf);
      master_fprintf(file,"\t%16.16lg\t%16.16lg",paths[0],paths[1]);
    }
  
  //energy
  if(pars.meas_energy)
    {
      const double energy=average_gauge_energy(conf);
      master_fprintf(file,"\t%16.16lg",energy);
    }
  
  //polyakov loop
  if(pars.meas_poly)
    {
      CRASH("reimplement");
      // complex poly;
      // average_polyakov_loop_lx_conf(poly,conf,0);
      // master_fprintf(file,"\t%+16.16lg\t%+16.16lg",poly[0],poly[1]);
    }
  
  master_fprintf(file,"\n");
}

//measure plaquette and polyakov loop, writing also acceptance
void measure_gauge_obs(const gauge_obs_meas_pars_t &pars,
		       const EoField<quad_su3>& conf,
		       const int& iconf,
		       const int& acc,
		       const gauge_action_name_t& gauge_action_name)
{
  const std::string path=pars.path;
  
  //open creating or appending
  FILE *file=open_file(path,conf_created?"w":"a");
  
  //paste into a temporary
  LxField<quad_su3> temp_conf("smoothed_conf",WITH_HALO_EDGES);
  paste_eo_parts_into_lx_vector(temp_conf,conf);
  
  if(not pars.use_smooth)
    {
      //header
      VERBOSITY_LV1_MASTER_PRINTF("Measuring gauge obs\n");
      master_fprintf(file,"%d\t%d",iconf,acc);
      
      measure_gauge_obs_internal(file,temp_conf,pars,gauge_action_name);
    }
  else
    {
      int nsmooth=0;
      bool finished;
      
      do
	{
	  //header
	  VERBOSITY_LV1_MASTER_PRINTF("Measuring gauge obs, nsmooth=%d/%d\n",nsmooth,pars.smooth_pars.nsmooth());
	  master_fprintf(file,"%d\t%d\t%d",iconf,acc,nsmooth);
	  
	  measure_gauge_obs_internal(file,temp_conf,pars,gauge_action_name);
	  
	  //get internal parameters
	  const smooth_pars_t::space_or_time_t &space_or_time=pars.smooth_pars.space_or_time;
	  const WhichDirs& dirs=
	    smooth_pars_t::get_dirs(space_or_time);
	  int staple_min_dir=smooth_pars_t::get_staple_min_dir(space_or_time);
	  
	  finished=smooth_lx_conf_until_next_meas(temp_conf,pars.smooth_pars,nsmooth,dirs,staple_min_dir);
	}
      while(not finished);
    }
  
  close_file(file);
}

//measure the polyakov correlators
void measure_poly_corrs(const poly_corr_meas_pars_t &pars,
			EoField<quad_su3>& eo_conf,
			const bool& conf_created)
{
  VERBOSITY_LV1_MASTER_PRINTF("Measuring Polyakov loop correlators\n");
  
  //merge conf
  LxField<quad_su3> lx_conf("conf",WITH_HALO_EDGES);
  paste_eo_parts_into_lx_vector(lx_conf,eo_conf);
  
  CRASH("tobe fixed");
  
  //hyp or ape
  //gauge_obs_temp_smear_pars_t smear_pars=pars.gauge_smear_pars;
  //if(smear_pars.use_hyp_or_ape_temp==0) hyp_smear_conf_dir(lx_conf,lx_conf,smear_pars.hyp_temp_alpha0,smear_pars.hyp_temp_alpha1,smear_pars.hyp_temp_alpha2,pars.dir);
  //else ape_single_dir_smear_conf(lx_conf,lx_conf,smear_pars.ape_temp_alpha,smear_pars.nape_temp_iters,pars.dir);
  VERBOSITY_LV1_MASTER_PRINTF("Plaquette after \"temp\" (%d) smear: %16.16lg\n",pars.dir,global_plaquette_lx_conf(lx_conf));
  
  //open
  FILE *fout=fopen(pars.path.c_str(),(conf_created or !fileExists(pars.path))?"w":"r+");
  if(fout==NULL) CRASH("opening %s",pars.path.c_str());
  if(fseek(fout,0,SEEK_END)) CRASH("seeking to the end");
  
  // //compute and print
  // complex temp;
  // average_and_corr_polyakov_loop_lx_conf(temp,fout,lx_conf,pars.dir,itraj);
  
  fclose(fout);
}

#define RANGE_GAUGE_MEAS(A,B)				\
  for(size_t B=0;B<drv->A.size();B++)			\
    if(measure_is_due(drv->A[B],iconf))

#define RANGE_FERMIONIC_MEAS_IF(DRV,OBS)				\
    for(size_t imeas=0;imeas<DRV->NAME2(OBS,meas).size();imeas++)	\
      if(DRV->if_meas_is_due_print(DRV->NAME2(OBS,meas)[imeas],itheory,iconf,#OBS))

#define RANGE_FERMIONIC_MEAS(DRV,OBS)					\
    RANGE_FERMIONIC_MEAS_IF(DRV,OBS)					\
    NAME2(measure,OBS)(temp,DRV->theories[itheory],DRV->NAME2(OBS,meas)[imeas],iconf,conf_created)

#define RANGE_FERMIONIC_MEAS_DEAD(DRV,OBS)				\
    RANGE_FERMIONIC_MEAS_IF(DRV,OBS)					\
    CRASH("not working")
    /*NAME2(measure,OBS)(temp,DRV->theories[itheory],DRV->NAME2(OBS,meas)[imeas],iconf,conf_created)*/

#define RANGE_FERMIONIC_MEAS_EXTENDED(DRV,OBS,...)			\
    RANGE_FERMIONIC_MEAS_IF(DRV,OBS)					\
    NAME2(measure,OBS)(temp,DRV->theories[itheory],DRV->NAME2(OBS,meas)[imeas],iconf,conf_created,__VA_ARGS__);

//measures
void measurements(EoField<quad_su3>& temp,
		  const EoField<quad_su3>& conf,
		  const int& iconf,
		  const int& acc,
		  const gauge_action_name_t& gauge_action_name)
{
  double meas_time=-take_time();
  
  temp=conf;
  
  RANGE_GAUGE_MEAS(plaq_pol_meas,i) measure_gauge_obs(drv->plaq_pol_meas[i],temp,iconf,acc,gauge_action_name);
  RANGE_GAUGE_MEAS(luppoli_meas,i) measure_poly_corrs(drv->luppoli_meas[i],temp,conf_created);
  RANGE_GAUGE_MEAS(top_meas,i)
    {
      top_meas_time[i]-=take_time();
      measure_topology_eo_conf(drv->top_meas[i],temp,iconf,conf_created);
      top_meas_time[i]+=take_time();
    }
  
  RANGE_GAUGE_MEAS(all_rects_meas,i) CRASH("reimplement");//measure_all_rectangular_paths(&drv->all_rects_meas[i],temp,iconf,conf_created);
  RANGE_GAUGE_MEAS(watusso_meas,i) CRASH("reimplement");//measure_watusso(&drv->watusso_meas[i],temp,iconf,conf_created);
  
  for(int itheory=0;itheory<drv->ntheories();itheory++)
    if(drv->any_fermionic_measure_is_due(itheory,iconf))
      {
	//smear
	drv->theories[itheory].fsmear_pars.smear(temp,conf);
	
	RANGE_FERMIONIC_MEAS_DEAD(drv,fermionic_putpourri);
	RANGE_FERMIONIC_MEAS_DEAD(drv,quark_rendens);
	RANGE_FERMIONIC_MEAS(drv,ellesettete);
	RANGE_FERMIONIC_MEAS_DEAD(drv,chir_zumba);
	RANGE_FERMIONIC_MEAS_DEAD(drv,qed_corr);
	//RANGE_FERMIONIC_MEAS_DEAD_EXTENDED(drv,spinpol,drv->theories[itheory].stout_pars,temp);
	RANGE_FERMIONIC_MEAS_DEAD(drv,magnetization);
	RANGE_FERMIONIC_MEAS_DEAD(drv,minmax_eigenvalues);
	//RANGE_FERMIONIC_MEAS_DEAD(drv,nucleon_corr);
	RANGE_FERMIONIC_MEAS(drv,meson_corr);
	RANGE_FERMIONIC_MEAS_DEAD(drv,spectral_proj);
	
	for(const TmclovTuningMeasPars& pars : drv->tmclov_tuning_meas)
	  if(pars.measure_is_due(itheory,iconf))
	    measure_tmclov_tuning(temp,drv->theories[itheory],pars,iconf,conf_created);
      }
  
  meas_time+=take_time();
  
  VERBOSITY_LV1_MASTER_PRINTF("Time to do all the measurement: %lg sec\n",meas_time);
}

//store conf when appropriate
void store_conf_if_necessary()
{
  if(drv->conf_pars.store_each!=0 and itraj%drv->conf_pars.store_each==0)
    {
      char path[1024];
      sprintf(path,drv->conf_pars.store_path.c_str(),itraj);
      write_conf(path,*conf);
      stored_last_conf=true;
    }
  else stored_last_conf=false;
}

/// Update the longest trajectory and measurement times with those of the last step
void increase_max_time_per_traj(const double init_traj_time,
				const double meas_time)
{
  const double step_time=
    broadcast(take_time()-init_traj_time);
  const double meas=
    broadcast(meas_time);
  max_traj_time=std::max(max_traj_time,step_time-meas);
  max_meas_time=std::max(max_meas_time,meas);
}

//check if we have enough time to make another conf
bool enough_time()
{
  //If no timing estimate is available, assume there’s time.
  if(max_traj_time==0)
    return true;
  
  // Measurements are expensive only after some trajectories, so their longest time is always added
  const double remaining_time=broadcast(drv->walltime-(take_time()-init_time));
  const bool can_continue=remaining_time>=max_traj_time+max_meas_time;
  VERBOSITY_LV2_MASTER_PRINTF("Remaining walltime: %.6f s, longest trajectory: %.6f s, longest measurement: %.6f s (%s)\n",
			      remaining_time,max_traj_time,max_meas_time,can_continue?"continuing":"stopping");
  
  return can_continue;
}

//check that we fulfill all condition to go on
bool check_if_continue()
{
  runningFile.requireHealthy();
  
  //check if to stop because stop present
  bool stop_present=fileExists("stop");
  if(stop_present)
    {
      VERBOSITY_LV1_MASTER_PRINTF("'Stop' file present, closing\n");
      return false;
    }
  
  // A restart file closes this job and is removed, so that the next job of an array starts normally
  const bool restart_present=fileExists("restart");
  if(restart_present)
    {
      MASTER_PRINTF("'Restart' file present, removing it and closing\n");
      removeFile("restart");
      return false;
    }
  
  //check if all traj performed
  bool finished_all_traj=not reversibility_check_in_progress and itraj>=drv->hmc_evol_pars.ntraj_tot;
  if(finished_all_traj)
    {
      VERBOSITY_LV1_MASTER_PRINTF("Requested trajectory %d, perfomed %d, closing\n",drv->hmc_evol_pars.ntraj_tot,itraj);
      file_touch("stop");
      return false;
    }
  
  //check time
  bool have_enough_time=enough_time();
  if(!have_enough_time)
    {
      VERBOSITY_LV1_MASTER_PRINTF("Running out of time, closing\n");
      return false;
    }
  
  return true;
}

/////////////////////////////////////////////////////////////////

/// Run forward production trajectories and pending backward checks
void run_program_for_production()
{
  ntraj_prod=0;
  auto& settings=drv->hmc_evol_pars;
  MASTER_PRINTF("\n");
  while(check_if_continue())
    {
      const double init_traj_time=take_time();
      double meas_time=0;
      if(reversibility_check_in_progress)
	{
	  if(conf_created)
	    CRASH("The running configuration is required to recover the trajectory and rational approximations");
	  
	  multipseudo_rhmc_step(*new_conf,*conf,drv->sea_theory(),settings,rat_appr,itraj,true);
	  reversibility_check_in_progress=false;
	}
      else
	{
	  std::string staged_checkpoint_path;
	  int acc=1;
	  if(settings.ntraj_tot!=0)
	    {
	      acc=generate_new_conf(itraj,staged_checkpoint_path);
	      ntraj_prod++;
	      itraj++;
	    }
	  
	  meas_time=-take_time();
	  measurements(*new_conf,*conf,itraj,acc,drv->sea_theory().gauge_action_name);
	  meas_time+=take_time();
	  const bool staged_check=not staged_checkpoint_path.empty();
	  if(staged_check or (drv->conf_pars.store_running and itraj%drv->conf_pars.store_running==0))
	    write_conf(drv->conf_pars.path,*conf);
	  
	  store_conf_if_necessary();
	  
	  if(staged_check)
	    {
	      mv(settings.reversibility_check_data_path,staged_checkpoint_path);
	      reversibility_check_in_progress=true;
	    }
	  
	  MASTER_PRINTF("\n");
	  conf_created=0;
	}
      
      increase_max_time_per_traj(init_traj_time,meas_time);
    }
  
  MASTER_PRINTF("Performed %d trajectories\n\n",ntraj_prod);
}

//run the program for "analysis"
void run_program_for_analysis()
{
  int nconf_analyzed=0;
  std::vector<std::string>::iterator it=drv->an_conf_list.begin();
  do
    {
      read_conf(*conf,it->c_str(),false);
      measurements(*new_conf,*conf,itraj,0,drv->sea_theory().gauge_action_name);
      
      runningFile.requireHealthy();
      
      nconf_analyzed++;
      it++;
    }
  while(it!=drv->an_conf_list.end() and !fileExists("stop") and enough_time());
  
  MASTER_PRINTF("Analyzed %d configurations\n\n",nconf_analyzed);
}

//print the statistic
void print_stat(const char* what,
		const double time,
		const int n,
		const int64_t flops=0)
{
  const double tot_time=take_time()-init_time;
  
  if(n)
    {
      MASTER_PRINTF("time to %s %d times: %lg s (%2.2g %c tot), %lg per iter",what,n,time,time*100/tot_time,'%',time/std::max(n,1));
      if(flops)
	MASTER_PRINTF(", %lg MFlop/s\n",flops*1e-6*n/(time?time:1));
      else
	MASTER_PRINTF("\n");
    }
}

/// Report staggered operator and multishift CG work for one field precision
template <typename Fund>
void print_solver_stats()
{
  constexpr size_t bits=8*sizeof(Fund);
  const auto& op=staggeredOperatorTiming<Fund>;
  const auto& cgm=cgmTiming<Fund>;
  print_stat(combine("apply FP%zu staggered operator",bits).c_str(),op.seconds,op.calls,1158*locVolh);
  print_stat(combine("FP%zu cgm invert (overhead)",bits).c_str(),cgm.overhead.seconds,cgm.overhead.calls);
  
  if(cgm.overhead.calls>0)
    for(size_t phase=0;phase<cgm.phases.size();phase++)
      print_stat(combine("FP%zu cgm invert (overhead%zu)",bits,phase+1).c_str(),
		 cgm.phases[phase],cgm.overhead.calls);
}

void in_main(int narg,char **arg)
{
  //check argument
  if(narg<2) CRASH("Use: %s input_file",arg[0]);
  
  //init simulation according to input file
  init_simulation(arg[1]);
  
  if(not runningFile.confirm())
    CRASH("Another instance took the running file %s",runningFile.path.c_str());
  
  ///////////////////////////////////////
  
  if(drv->run_mode==driver_t::EVOLUTION_MODE)
    run_program_for_production();
  else
    run_program_for_analysis();
  
  /////////////////////////////////////// timings /////////////////////////////////
  
  print_solver_stats<float>();
  print_solver_stats<double>();
  print_stat("cg invert (overhead)",cg_inv_over_time,ncg_inv);
  print_stat("mixed force FP32 solve and conversion",mixedForceTiming.provisional.seconds,mixedForceTiming.provisional.calls);
  print_stat("mixed force FP64 verification and workspace",mixedForceTiming.verification.seconds,mixedForceTiming.verification.calls);
  print_stat("mixed force FP64 correction",mixedForceTiming.correction.seconds,mixedForceTiming.correction.calls);
  print_stat("stout smearing",stout_time,nstout);
  print_stat("stout remapping",stout_remap_time,nstout_remap);
  print_stat("hex smearing",hex_time,nhex);
  print_stat("hex remapping",hex_remap_time,nhex_remap);
  print_stat("compute gluon force",gluon_force_time,ngluon_force,((drv->sea_theory().gauge_action_name!=WILSON_GAUGE_ACTION)?
								  flops_per_link_gauge_tlSym:flops_per_link_gauge_Wilson)*NDIM*locVol);
  print_stat("compute quark force (overhead)",quark_force_over_time,nquark_force_over);
  print_stat("evolve the gauge conf with momenta",conf_evolve_time,nconf_evolve);
  print_stat("remap geometry of vectors",remap_time,nremap);
  print_stat("unitarize the conf",unitarize_time,nunitarize);
  print_stat("read",read_conf_time,nread_conf);
  print_stat("write",write_conf_time,nwrite_conf);
  for(size_t i=0;i<drv->top_meas.size();i++)
    MASTER_PRINTF("time to perform the %zu topo meas (%s): %lg (%2.2g %c tot)\n",i,drv->top_meas[i].path.c_str(),top_meas_time[i],
		  top_meas_time[i]*100/(take_time()-init_time),'%');
  
  close_simulation();
}

int main(int narg,char **arg)
{
  initNissa(narg,arg);
  in_main(narg,arg);
  closeNissa();
  
  return 0;
}
