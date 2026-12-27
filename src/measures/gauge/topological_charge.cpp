#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <algorithm>

#include "geometry/geometry_mix.hpp"
#include "io/endianness.hpp"
#include "new_types/complex.hpp"
#include "new_types/su3.hpp"
#include "operations/fft.hpp"
#include "operations/remap_vector.hpp"
#include "routines/ios.hpp"
#include "topological_charge.hpp"

namespace nissa
{
  /// Computes the four leaves on all sites
  void four_leaves(LxField<as2t_su3>& leavesSumm,
		   const LxField<quad_su3>& conf)
  {
    conf.updateEdges();
    
    PAR(0,locVol,
	CAPTURE(TO_READ(conf),
		TO_WRITE(leavesSumm)),
	ivol,
	{
	  four_leaves_point(leavesSumm[ivol],conf,ivol);
	});
  }
  
  /// Measure the topological charge site by site
  void local_topological_charge(LxField<double>& charge,
				const LxField<quad_su3>& conf)
  {
    const double norm_fact=1/(128*M_PI*M_PI);
    
    LxField<as2t_su3> leaves("leaves");
    
    charge.reset();
    
    //compute the clover-shape paths
    four_leaves(leaves,conf);
    
    //list the three combinations of plans
    constexpr int plan_id[3][2]={{0,5},{1,4},{2,3}};
    
    //loop on the three different combinations of plans
    for(int iperm=0;iperm<3;iperm++)
      {
	//take the index of the two plans
	const int ip0=plan_id[iperm][0];
	const int ip1=plan_id[iperm][1];
	
	PAR(0,locVol,
	    CAPTURE(iperm,
		    norm_fact,
		    ip0,ip1,
		    TO_READ(conf),
		    TO_READ(leaves),
		    TO_WRITE(charge)),
	    ivol,
	    {
	      constexpr int sign[3]={1,-1,1};
	     
	     //products
	     su3 clock,aclock;
	     unsafe_su3_prod_su3_dag(clock,leaves[ivol][ip0],leaves[ivol][ip1]);
	     unsafe_su3_prod_su3(aclock,leaves[ivol][ip0],leaves[ivol][ip1]);
	     
	     //take the trace
	     complex tclock,taclock;
	     su3_trace(tclock,clock);
	     su3_trace(taclock,aclock);
	     
	     //takes the combination with appropriate sign
	     charge[ivol]+=sign[iperm]*(tclock[RE]-taclock[RE])*norm_fact;
	    });
      }
    
    charge.invalidateHalo();
  }
  
  /// Average over the lattice of the energy density of the clover field strength, a^4 E
  ///
  /// F_munu=(Q_munu-Q_munu^dagger)/8, Q being the sum of the four leaves, made traceless, and
  /// E=-sum_{mu<nu} tr(F_munu^2), the plaquette one being 2 sum_{mu<nu} Re tr(1-U_munu)
  double average_clover_energy_density(const LxField<quad_su3>& conf)
  {
    LxField<as2t_su3> leaves("leaves");
    four_leaves(leaves,conf);
    
    LxField<double> density("clover energy density");
    PAR(0,locVol,
	CAPTURE(TO_READ(leaves),
		TO_WRITE(density)),
	ivol,
	{
	  double e=0;
	  for(int iplan=0;iplan<6;iplan++)
	    {
	      const auto& q=leaves[ivol][iplan];
	      
	      // Antihermitian part over 8, then traceless
	      su3 f;
	      for(int i=0;i<NCOL;i++)
		for(int j=0;j<NCOL;j++)
		  {
		    f[i][j][RE]=(q[i][j][RE]-q[j][i][RE])/8;
		    f[i][j][IM]=(q[i][j][IM]+q[j][i][IM])/8;
		  }
	      const double trace=
		(f[0][0][IM]+f[1][1][IM]+f[2][2][IM])/NCOL;
	      for(int i=0;i<NCOL;i++)
		f[i][i][IM]-=trace;
	      
	      // -Re tr(F^2)
	      for(int i=0;i<NCOL;i++)
		for(int j=0;j<NCOL;j++)
		  e-=f[i][j][RE]*f[j][i][RE]-f[i][j][IM]*f[j][i][IM];
	    }
	  density[ivol]=e;
	});
    
    double total;
    density.reduce(total);
    
    return total/glbVol;
  }
  
  /// total topological charge
  double total_topological_charge_lx_conf(const LxField<quad_su3>& conf)
  {
    LxField<double> charge("charge");
    local_topological_charge(charge,conf);
    
    double totCharge;
    charge.reduce(totCharge);
    
    return totCharge;
  }
  
  /// Wrapper for eos case
  double total_topological_charge_eo_conf(const EoField<quad_su3>& eoConf)
  {
    //convert to lx
    LxField<quad_su3> lxConf("lx_conf",WITH_HALO);
    paste_eo_parts_into_lx_vector(lxConf,eoConf);
    
    return total_topological_charge_lx_conf(lxConf);
  }
  
  //compute the correlator between topological charge
  void compute_topo_corr(const LxField<double>& charge,
			 const bool timeMomRep)
  {
    //pass to complex
    LxField<complex> ccharge("ccharge");
    
    PAR(0,locVol,
	CAPTURE(TO_WRITE(ccharge),
		TO_READ(charge)),
	ivol,
	{
	  complex_put_to_real(ccharge[ivol],charge[ivol]);
	});
    
    //transform
    fft4d(ccharge,allDirs,+1,true/*normalize*/);
    
    //multiply to build correlators
    PAR(0,locVol,
	CAPTURE(TO_WRITE(ccharge)),
	ivol,
	{
	  safe_complex_prod(ccharge[ivol],ccharge[ivol],ccharge[ivol]);
	});
    
    //transform back
    fft4d(ccharge,timeMomRep?onlyDir[0]:allDirs,-1,false/*do not normalize*/);
    
    //return to double
    PAR(0,locVol,
	CAPTURE(TO_WRITE(ccharge),
		TO_READ(charge)),
	ivol,
	{
	  charge[ivol]=ccharge[ivol][RE];
	});
  }
  
  //store only 1/16 of the file
  void storeTopoCorr(FILE* file,
		     LxField<double> corr,
		     const int64_t itraj,
		     const int64_t nSmooth,
		     const double& top,
		     const vector_remap_t& topo_corr_rem)
  {
    double* gpuCorrPtr=
      corr.template getPtr<defaultMemorySpace>();
    
    topo_corr_rem.remap(gpuCorrPtr,gpuCorrPtr,sizeof(double));
    
    //change endianness to little
    if(not LittleEndian)
      {
	fixFromNativeEndianness<LittleEndian>(itraj);
	
	FOR_EACH_SITE_DEG_OF_FIELD(corr,
				   CAPTURE(TO_WRITE(corr)),
				   site,
				   iDeg,
				   {
				     fixFromNativeEndianness<LittleEndian>(corr(site,iDeg));
				   });
	
	fixFromNativeEndianness<LittleEndian>(top);
      }
    
    //write conf id and top charge
    if(rank==0)
      {
	if(const off_t nwr=
	   fwrite(&itraj,sizeof(int64_t),1,file);nwr!=1)
	  CRASH("wrote %ld int64_t instead of 1",nwr);
	
	if(const off_t nwr=
	   fwrite(&top,sizeof(double),1,file);nwr!=1)
	  CRASH("wrote %ld doubles instead of 1",nwr);
	
	if(const off_t nwr=
	   fwrite(&nSmooth,sizeof(int64_t),1,file);nwr!=1)
	  CRASH("wrote %ld int64_t instead of 1",nwr);
      }
    else
      if(fseek(file,2*sizeof(int64_t)+sizeof(double),SEEK_CUR))
	CRASH("seeking");
    MPI_Barrier(MPI_COMM_WORLD);
    
    //find which piece has to write data
    int64_t glbSextinantVolume=1;
    for(int mu=0;mu<NDIM;mu++)
      glbSextinantVolume*=glbSize[mu]/2+1;
    MASTER_PRINTF("Total amount of points: %ld\n",glbSextinantVolume);
    
    //fix possible exceding boundary
    const int64_t locSextinantVolume=
      (glbSextinantVolume+(nranks-1))/nranks;
    MASTER_PRINTF("Local amount of points at max: %ld\n",locSextinantVolume);
    
    const int64_t istart=std::min(glbSextinantVolume,locSextinantVolume*rank);
    const int64_t iend=std::min(glbSextinantVolume,istart+locSextinantVolume);
    const int64_t loc_data=iend-istart;
    
    //take original position of the file
    const off_t ori=
      ftell(file);
    
    //jump to the correct point in the file
    if(loc_data!=0)
      if(fseek(file,ori+istart*sizeof(double),SEEK_SET))
	CRASH("seeking");
    
    //write if something has to be written
    if(loc_data!=0)
      {
	LxField<double,SpaceTimeLayout::GPU /* fine */,MemorySpace::CPU> hostCorr("hostCorr");
	hostCorr=corr;
	
	const double* cpuCorrPtr=
	  hostCorr.template getPtr<MemorySpace::CPU>();
	
	const int nbytesToWrite=
	  loc_data*sizeof(double);
	const off_t nbytesWrote=
	  fwrite(cpuCorrPtr,1,nbytesToWrite,file);
	if(nbytesWrote!=nbytesToWrite)
	  CRASH("wrote %ld bytes instead of %d, error: %s",nbytesWrote,nbytesToWrite,strerror(errno));
      }
    
    //point to after the data
    fseek(file,ori+glbSextinantVolume*sizeof(double),SEEK_SET);
  }
  
  //measure the topological charge
  void measure_topology_lx_conf(const TopMeasPars &pars,
				const LxField<quad_su3>& unsmoothedConf,
				const int& iconf,
				const bool& confCreated,
				const bool& preserveUnsmoothed)
  {
    /// Output file for measure
    FILE* file=
      open_file(pars.path,confCreated?"w":"a");
    
    /// Correlation file
    FILE* corrFile{nullptr};
    
    /// Optional remapper
    if(pars.measCorr)
      {
	corrFile=fopen(pars.corrPath.c_str(),(confCreated or not fileExists(pars.corrPath))?"w":"r+");
	if(not corrFile)
	  CRASH("opening %s",pars.corrPath.c_str());
	
	if(fseek(corrFile,0,SEEK_END))
	  CRASH("seeking to the end");
      }
    
    //allocate a temorary conf to be smoothed
    LxField<double> charge("charge");
    LxField<quad_su3> smoothedConf("smoothed_conf",WITH_HALO_EDGES);
    smoothedConf=unsmoothedConf;
    
    int nSmooth=0;
    bool finished;
    do
      {
	/// Plaquette
	const double plaq=
	  global_plaquette_lx_conf(smoothedConf);
	
	local_topological_charge(charge,smoothedConf);
	
	//total charge
	double totCharge;
	charge.reduce(totCharge);
	
	/// Energy density of the clover field strength, the plaquette giving the other definition
	const double cloverEnergy=
	  average_clover_energy_density(smoothedConf);
	
	master_fprintf(file,"%d %d %+16.16lg %16.16lg %16.16lg\n",iconf,nSmooth,totCharge,plaq,cloverEnergy);
	
	//correlators if asked
	if(pars.measCorr and nSmooth%pars.measCorr==0)
	  {
	    compute_topo_corr(charge,pars.timeMomRep);
	    storeTopoCorr(corrFile,charge,iconf,nSmooth,totCharge,lxToSextinantsRemapper());
	  }
	
	finished=smooth_lx_conf_until_next_meas(smoothedConf,pars.smoothPars,nSmooth);
      }
    while(not finished);
    
    close_file(file);
    if(pars.measCorr)
      fclose(corrFile);
  }
  
  void measure_topology_eo_conf(const TopMeasPars &pars,
				const EoField<quad_su3>& unsmoothed_conf_eo,
				const int& iconf,
				const bool& conf_created)
  {
    LxField<quad_su3> unsmoothed_conf_lx("unsmoothed_conf_lx",WITHOUT_HALO);
    paste_eo_parts_into_lx_vector(unsmoothed_conf_lx,unsmoothed_conf_eo);
    measure_topology_lx_conf(pars,unsmoothed_conf_lx,iconf,conf_created,false);
  }
  
  //compute the topological staples site by site
  void topological_staples(LxField<quad_su3>& staples,
			   const LxField<quad_su3>& conf)
  {
    LxField<as2t_su3> leaves("leaves",WITH_HALO_EDGES);
    
    //compute the clover-shape paths
    four_leaves(leaves,conf);
    
    //takes the anti-symmetric part (apart from a factor 2), in an horrendous way
    PAR(0,locVol,
	CAPTURE(TO_WRITE(leaves)),
	ivol,
	{
	  for(int imunu=0;imunu<6;imunu++)
	    {
	      auto u=leaves[ivol][imunu];
	      for(int ic1=0;ic1<NCOL;ic1++)
		for(int ic2=ic1;ic2<NCOL;ic2++)
		  { //do not look here please, it is better to put a carpet on this uglyness
		    u[ic2][ic1][0]=-(u[ic1][ic2][0]=u[ic1][ic2][0]-u[ic2][ic1][0]);
		    u[ic2][ic1][1]=+(u[ic1][ic2][1]=u[ic1][ic2][1]+u[ic2][ic1][1]);
		  }
	    }
	});
    
    leaves.invalidateHalo();
    leaves.updateEdges();
    
    //loop on the three different combinations of plans
    staples.reset();
    PAR(0,locVol,
	CAPTURE(TO_READ(conf),
		TO_READ(leaves),
		TO_WRITE(staples)),
	A,
	{
	  //list the plan and coefficients for each staples
	  const int plan_perp[4][3]={{ 5, 4, 3},{ 5, 2, 1},{ 4, 2, 0},{ 3, 1, 0}};
	  const int plan_sign[4][3]={{+1,-1,+1},{-1,+1,-1},{+1,-1,+1},{-1,+1,-1}};
	  
	  for(int mu=0;mu<NDIM;mu++) //link direction
	    for(int inu=0;inu<NDIM-1;inu++)              //  E---F---C
	      {                                          //  |   |   | mu
		int nu=perpDirs[mu][inu];                //  D---A---B
		//this gives the other pair element      //        nu
		int iplan=plan_perp[mu][inu];
		
		//takes neighbours
		int B=loclxNeighup[A][nu];
		int C=loclxNeighup[B][mu];
		int D=loclxNeighdw[A][nu];
		int E=loclxNeighup[D][mu];
		int F=loclxNeighup[A][mu];
		
		//compute ABC, BCF and the full SU(3) staple, ABCF
		su3 ABC,BCF,ABCF;
		unsafe_su3_prod_su3(ABC,conf[A][nu],conf[B][mu]);
		unsafe_su3_prod_su3_dag(BCF,conf[B][mu],conf[F][nu]);
		unsafe_su3_prod_su3_dag(ABCF,ABC,conf[F][nu]);
		
		//compute ADE, DEF and the full SU(3) staple, ADEF
		su3 ADE,DEF,ADEF;
		unsafe_su3_dag_prod_su3(ADE,conf[D][nu],conf[D][mu]);
		unsafe_su3_prod_su3(DEF,conf[D][mu],conf[E][nu]);
		unsafe_su3_prod_su3(ADEF,ADE,conf[E][nu]);
		
		//local summ and temp
		su3 loc_staples,temp;
		su3_put_to_zero(loc_staples);
		//insert the leave in the four possible forward positions
		
		unsafe_su3_prod_su3(loc_staples,leaves[A][iplan],ABCF);     //insertion on A
		unsafe_su3_prod_su3(temp,conf[A][nu],leaves[B][iplan]);
		su3_summ_the_prod_su3(loc_staples,temp,BCF);                //insertion on B
		unsafe_su3_prod_su3(temp,ABC,leaves[C][iplan]);
		su3_summ_the_prod_su3_dag(loc_staples,temp,conf[F][nu]);    //insertion on C
		su3_summ_the_prod_su3(loc_staples,ABCF,leaves[F][iplan]);   //insertion on F
	      
		//insert the leave in the four possible backward positions
		su3_summ_the_dag_prod_su3(loc_staples,leaves[A][iplan],ADEF);    //insertion on A
		unsafe_su3_dag_prod_su3_dag(temp,conf[D][nu],leaves[D][iplan]);
		su3_summ_the_prod_su3(loc_staples,temp,DEF);                     //insertion on D
		unsafe_su3_prod_su3_dag(temp,ADE,leaves[E][iplan]);
		su3_summ_the_prod_su3(loc_staples,temp,conf[E][nu]);             //insertion on E
		su3_summ_the_prod_su3_dag(loc_staples,ADEF,leaves[F][iplan]);    //insertion on F
		
		//summ or subtract, according to the coefficient
		if(plan_sign[mu][inu]==+1) su3_summassign(staples[A][mu],loc_staples);
		else                       su3_subtassign(staples[A][mu],loc_staples);
	      }
	});
    
    staples.invalidateHalo();
  }
}
