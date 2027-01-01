#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <optional>

#include "base/fieldRng.hpp"
#include "dirac_operators/tmQ/dirac_operator_tmQ.hpp"
#include "geometry/geometry_lx.hpp"
#include "geometry/geometry_mix.hpp"
#include "hmc/backfield.hpp"
#include "hmc/tune/tmclov_tuning.hpp"
#include "inverters/twisted_clover/cg_invert_tmclovD_eoprec.hpp"
#include "linalgs/reduce.hpp"
#include "new_types/dirac.hpp"
#include "operations/su3_paths/clover_term.hpp"
#include "routines/ios.hpp"
#include "threads/threads.hpp"

namespace nissa
{
  namespace
  {
    /// Insertion of the derivative of the Dirac operator with respect to one parameter
    ///
    /// D=1/(2*kappa)+Cl-H/2+i*mass*gamma5, with Cl linear in cSW
    struct TmclovTuningInsertion
    {
      /// Derivative being inserted
      TmclovTuningDeriv deriv;
      
      /// Hopping parameter
      double kappa;
      
      /// Clover term at unit cSW, dD/dcSW
      const LxField<clover_term_t>& unitClover;
      
      /// Write dD/dlambda*in into out
      void operator()(LxField<spincolor>& out,
		      const LxField<spincolor>& in) const
      {
	const double kappaFactor=-1/(2*kappa*kappa);
	const TmclovTuningDeriv d=deriv;
	
	PAR(0,locVol,
	    CAPTURE(d,kappaFactor,
		    TO_WRITE(out),
		    TO_READ(in),
		    cl=unitClover.getReadable()),
	    site,
	    {
	      if(d==TUNING_D_KAPPA)
		{
		  spincolor_prod_double(out[site],in[site],kappaFactor);
		}
	      else if(d==TUNING_D_MASS)
		{
		  // i*gamma5, gamma5 being diagonal in the chiral basis
		  for(int id=0;id<NDIRAC;id++)
		    for(int ic=0;ic<NCOL;ic++)
		      {
			const double g=(id<NDIRAC/2)?+1:-1;
			out[site][id][ic][RE]=-g*in[site][id][ic][IM];
			out[site][id][ic][IM]=+g*in[site][id][ic][RE];
		      }
		}
	      else
		{
		  unsafe_apply_point_chromo_operator_to_spincolor(out[site],cl[site],in[site]);
		}
	    });
      }
    };
    
    /// Add b^dagger*A*a, summed over spin and colour, to each site of out
    void summ_the_bilinear(LxField<complex>& out,
			   const LxField<spincolor>& b,
			   const dirac_matr& A,
			   const LxField<spincolor>& a)
    {
      PAR(0,locVol,
	  CAPTURE(A,
		  TO_WRITE(out),
		  TO_READ(a),
		  TO_READ(b)),
	  site,
	  {
	    for(int id=0;id<NDIRAC;id++)
	      {
		complex c={0,0};
		for(int ic=0;ic<NCOL;ic++)
		  complex_summ_the_conj1_prod(c,b[site][id][ic],a[site][A.pos[id]][ic]);
		complex_summ_the_prod(out[site],c,A.entr[id]);
	      }
	  });
    }
  }
  
  void apply_tmclov_tuning_insertion(LxField<spincolor>& out,
				     const TmclovTuningDeriv deriv,
				     const double kappa,
				     const LxField<clover_term_t>& unitClover,
				     const LxField<spincolor>& in)
  {
    const TmclovTuningInsertion insertion{deriv,kappa,unitClover};
    insertion(out,in);
  }
  
  namespace
  {
    /// Solve D(massSign*mass)*out=in for the given quark, iterating in single precision if asked
    void invert_tmclov_tuning(LxField<spincolor>& out,
			      const LxField<quad_su3>& conf,
			      const TmclovTuningQuark& q,
			      const double massSign,
			      const double residue,
			      const LxField<spincolor>& in,
			      const bool mixedPrecision)
    {
      const int maxIterations=1000000;
      inv_tmclovD_cg_eoprec(out,std::nullopt,conf,q.kappa,AnisDopPars{},q.cSW,massSign*q.mass,maxIterations,residue,in,mixedPrecision);
    }
    
    /// Multiply by gamma5, diagonal in the chiral basis
    void gamma5_prod(LxField<spincolor>& out,
		     const LxField<spincolor>& in)
    {
      PAR(0,locVol,
	  CAPTURE(TO_WRITE(out),
		  TO_READ(in)),
	  site,
	  {
	    for(int id=0;id<NDIRAC;id++)
	      {
		const double g=(id<NDIRAC/2)?+1:-1;
		color_prod_double(out[site][id],in[site][id],g);
	      }
	  });
    }
    
    /// Write Gamma*in on the time slice t, zero elsewhere, into out
    void time_slice_gamma_prod(LxField<spincolor>& out,
			       const dirac_matr& Gamma,
			       const int t,
			       const LxField<spincolor>& in)
    {
      PAR(0,locVol,
	  CAPTURE(Gamma,t,
		  TO_WRITE(out),
		  TO_READ(in)),
	  site,
	  {
	    if(glbCoordOfLoclx[site][0]==t)
	      unsafe_dirac_prod_spincolor(out[site],Gamma,in[site]);
	    else
	      spincolor_put_to_zero(out[site]);
	  });
    }
    
    /// Sum over the lattice of b^dagger*a
    void global_scalar_prod(complex& res,
			    const LxField<spincolor>& b,
			    const LxField<spincolor>& a,
			    LxField<complex>& density)
    {
      density.reset();
      summ_the_bilinear(density,b,base_gamma[0],a);
      
      PROVIDE_COMPLEX_VECTOR(sums,glbSize[0]);
      glb_reduce(sums,density,locVol,glbSize[0],locSize[0],glbCoordOfLoclx[0][0]);
      
      complex_put_to_zero(res);
      for(int t=0;t<glbSize[0];t++)
	complex_summassign(res,sums[t]);
    }
  }
  
  std::array<complex,3> tmclov_tuning_traces(const LxField<quad_su3>& conf,
					     const TmclovTuningQuark& quark,
					     const double residue,
					     const LxField<spincolor>& eta,
					     const bool direct,
					     const bool mixedPrecision,
					     std::vector<double>* loop)
  {
    if(direct and loop)
      CRASH("the traces of the propagator need the solve on eta, not the direct ones");
    
    LxField<clover_term_t> unitClover("tuning unit clover");
    clover_term(unitClover,1.0,conf);
    
    LxField<spincolor> inserted("tuning inserted noise",WITH_HALO);
    LxField<spincolor> sol("tuning trace solution",WITH_HALO);
    LxField<complex> density("tuning trace density");
    
    // chi=D^-dagger*eta=gamma5*D(-mass)^-1*gamma5*eta, so that eta^dagger*D^-1*X*eta=chi^dagger*X*eta
    LxField<spincolor> chi("tuning trace chi",WITH_HALO);
    if(not direct)
      {
	gamma5_prod(inserted,eta);
	invert_tmclov_tuning(sol,conf,quark,-1,residue,inserted,mixedPrecision);
	gamma5_prod(chi,sol);
      }
    
    // chi^dagger(y)*eta(y)=sum_x eta^dagger(x)*D^-1(x,y)*eta(y) estimates the trace of D^-1 at y
    if(loop)
      {
	density.reset();
	summ_the_bilinear(density,chi,base_gamma[0],eta);
	
	const int T=glbSize[0];
	PROVIDE_COMPLEX_VECTOR(sums,T);
	glb_reduce(sums,density,locVol,T,locSize[0],glbCoordOfLoclx[0][0]);
	
	loop->resize(T);
	for(int t=0;t<T;t++)
	  (*loop)[t]=sums[t][RE];
      }
    
    std::array<complex,3> res;
    for(int i=0;i<3;i++)
      {
	const TmclovTuningDeriv ideriv=
	  static_cast<TmclovTuningDeriv>(TUNING_D_KAPPA+i);
	apply_tmclov_tuning_insertion(inserted,ideriv,quark.kappa,unitClover,eta);
	
	if(direct)
	  {
	    invert_tmclov_tuning(sol,conf,quark,+1,residue,inserted,mixedPrecision);
	    global_scalar_prod(res[i],eta,sol,density);
	  }
	else
	  global_scalar_prod(res[i],chi,inserted,density);
      }
    
    return res;
  }
  
  TmclovTuningCorrelators compute_tmclov_tuning_correlators(const LxField<quad_su3>& conf,
							     const TmclovTuningQuark& quark,
							     const TmclovTuningQuark& spectator,
							     const double residue,
							     const int nhits,
							     const int nSeaHits,
							     const int deg,
							     const rnd_t noise,
							     const uint32_t seed,
							     const bool mixedPrecision)
  {
    const int T=glbSize[0];
    TmclovTuningCorrelators res(T);
    
    // gamma5*Gamma at the sink in the twisted basis, the source gamma5 cancelling against the one
    // of the conjugated propagator: the physical V0 and A0 of the charged pion are the twisted A0
    // and V0, while for two quarks of the same r the physical S0P5 is the twisted P5S0, equal to
    // S0P5 by reflection, the physical P5P5 the twisted S0S0, and the physical A0 is not rotated.
    // The vector current inserted in P5V0P5 is the same in the two bases
    std::array<dirac_matr,nTmclovTuningCorrs> sinks;
    sinks[TUNING_P5P5]=base_gamma[0];
    sinks[TUNING_V0P5]=dirac_prod(base_gamma[5],base_gamma[9]);
    sinks[TUNING_S0P5]=base_gamma[5];
    sinks[TUNING_P5P5_SAME]=base_gamma[5];
    sinks[TUNING_A0P5]=dirac_prod(base_gamma[5],base_gamma[4]);
    sinks[TUNING_A0P5_SAME]=dirac_prod(base_gamma[5],base_gamma[9]);
    sinks[TUNING_P5V0P5]=base_gamma[0];
    
    // Component kept, its sign, and whether the other one vanishes on each gauge configuration;
    // the twisted S0S0 enters with the sign making the pion correlator positive, A0P5 with the one
    // giving Z_V*d/dt A0P5=2*mass*P5P5
    const std::array<int,nTmclovTuningCorrs> kept{RE,RE,IM,RE,IM,IM,RE};
    const std::array<double,nTmclovTuningCorrs> sign{+1,+1,+1,-1,-1,+1,+1};
    const std::array<bool,nTmclovTuningCorrs> exactlyKept{true,true,false,false,true,false,false};
    
    // Time of the insertion of P5V0P5, from the source
    const int dtInsertion=
      tmclovTuningInsertionTime(T);
    
    LxField<clover_term_t> unitClover("tuning unit clover");
    clover_term(unitClover,1.0,conf);
    
    // Private noise stream, leaving the global generator untouched
    FieldRngStream stream;
    stream.init(seed);
    
    auto invert=[&](LxField<spincolor>& out,
		    const TmclovTuningQuark& q,
		    const double massSign,
		    const LxField<spincolor>& in)
    {
      invert_tmclov_tuning(out,conf,q,massSign,residue,in,mixedPrecision);
    };
    
    // phi solves with the twisted mass, phiOpp and chi with the opposite one on the P5 and S0
    // sources of the twisted basis, psi is the derivative of phi, phiSeq carries the insertion
    // of the vector current
    LxField<spincolor> phi("tuning phi",WITH_HALO);
    LxField<spincolor> phiOpp("tuning opposite phi",WITH_HALO);
    LxField<spincolor> chi("tuning chi",WITH_HALO);
    LxField<spincolor> psiKappa("tuning psi kappa",WITH_HALO);
    LxField<spincolor> psiMass("tuning psi mass",WITH_HALO);
    LxField<spincolor> psiCsw("tuning psi cSW",WITH_HALO);
    LxField<spincolor> phiSeq("tuning sequential phi",WITH_HALO);
    LxField<spincolor> source("tuning source",WITH_HALO);
    LxField<spincolor> sourceS("tuning scalar source",WITH_HALO);
    LxField<spincolor> inserted("tuning inserted source",WITH_HALO);
    LxField<complex> density("tuning density");
    
    /// Derivative of phi for each of kappa, mass and cSW
    const std::array<LxField<spincolor>*,3> psi{&psiKappa,&psiMass,&psiCsw};
    
    // Left line of each correlator: phi for opposite r, phiOpp and chi for the same r; the right
    // one is phi, but for the insertion
    const std::array<const LxField<spincolor>*,nTmclovTuningCorrs> left{&phi,&phi,&phiOpp,&chi,&phi,&chi,&phi};
    const std::array<const LxField<spincolor>*,nTmclovTuningCorrs> right{&phi,&phi,&phi,&phi,&phi,&phi,&phiSeq};
    
    double maxKept=0,maxDiscarded=0;
    
    // Accumulate the kept component of a contraction, normalized per source site and hit
    auto accumulate=[&](const int icorr,
			const int ideriv,
			const double factor,
			const int t0)
    {
      // Sum each time slice, the density being used as workspace
      PROVIDE_COMPLEX_VECTOR(sums,T);
      glb_reduce(sums,density,locVol,T,locSize[0],glbCoordOfLoclx[0][0]);
      
      const double norm=sign[icorr]*factor/(glbSpatVol*nhits);
      for(int t=0;t<T;t++)
	{
	  const complex& c=
	    sums[(t+t0)%T];
	  
	  res.data[icorr][ideriv][t]+=c[kept[icorr]]*norm;
	  
	  if(exactlyKept[icorr])
	    {
	      maxKept=std::max(maxKept,std::fabs(c[kept[icorr]]));
	      maxDiscarded=std::max(maxDiscarded,std::fabs(c[1-kept[icorr]]));
	    }
	}
    };
    
    for(int ihit=0;ihit<nhits;ihit++)
      {
	complex draw;
	stream.drawScalar(draw);
	const int t0=
	  std::min(T-1,static_cast<int>(draw[RE]*T));
	
	// Propagators from the noise on the time slice: the one-end trick with the quark of
	// opposite mass, solved on gamma5*Gamma^dagger*eta, gives the source Gamma
	fill_random_field(source,stream.getDrawer<spincolor>(),noise,t0,0);
	VERBOSITY_LV2_MASTER_PRINTF("Tuning hit %d/%d, source time %d\n",ihit+1,nhits,t0);
	gamma5_prod(sourceS,source);
	
	// Solves with the twisted mass: phi, the sequential propagator through the vector current
	// on the time slice of the insertion, and psi=dphi/dlambda=-D^-1*dD/dlambda*phi
	auto solveTwisted=[&]()
	{
	  invert(phi,quark,+1,source);
	  
	  time_slice_gamma_prod(inserted,base_gamma[4],(t0+dtInsertion)%T,phi);
	  invert(phiSeq,quark,+1,inserted);
	  
	  for(const TmclovTuningDeriv ideriv : {TUNING_D_KAPPA,TUNING_D_MASS,TUNING_D_CSW})
	    {
	      LxField<spincolor>& psiDeriv=
		*psi[ideriv-TUNING_D_KAPPA];
	      
	      apply_tmclov_tuning_insertion(inserted,ideriv,quark.kappa,unitClover,phi);
	      invert(psiDeriv,quark,+1,inserted);
	      psiDeriv*=-1.0;
	    }
	};
	
	// Solves with the opposite twisted mass
	auto solveOpposite=[&]()
	{
	  invert(phiOpp,spectator,-1,source);
	  invert(chi,spectator,-1,sourceS);
	};
	
	// The order of the two groups alternates, so that the external solver changes the sign of
	// the twisted mass once per hit, the last hit ending with the opposite mass of the sea hits
	if((nhits-1-ihit)%2==0)
	  {
	    solveTwisted();
	    solveOpposite();
	  }
	else
	  {
	    solveOpposite();
	    solveTwisted();
	  }
	
	for(int icorr=0;icorr<nTmclovTuningCorrs;icorr++)
	  {
	    density.reset();
	    summ_the_bilinear(density,*left[icorr],sinks[icorr],*right[icorr]);
	    accumulate(icorr,TUNING_VALUE,1,t0);
	  }
	
	// psi enters on both lines for opposite r, and on one line, doubled, for the same r
	for(const TmclovTuningDeriv ideriv : {TUNING_D_KAPPA,TUNING_D_MASS,TUNING_D_CSW})
	  {
	    const LxField<spincolor>& psiDeriv=
	      *psi[ideriv-TUNING_D_KAPPA];
	    
	    for(int icorr=0;icorr<nTmclovTuningCorrs;icorr++)
	      if(tmclovTuningHasDerivs[icorr])
		{
		  density.reset();
		  summ_the_bilinear(density,*left[icorr],sinks[icorr],psiDeriv);
		  if(tmclovTuningSameR[icorr])
		    accumulate(icorr,ideriv,2,t0);
		  else
		    {
		      summ_the_bilinear(density,psiDeriv,sinks[icorr],phi);
		      accumulate(icorr,ideriv,1,t0);
		    }
		}
	  }
      }
    
    res.discarded=(maxKept>0)?maxDiscarded/maxKept:0;
    
    for(int icorr=0;icorr<nTmclovTuningCorrs;icorr++)
      if(not tmclovTuningHasDerivs[icorr])
	for(int ideriv=TUNING_D_KAPPA;ideriv<nTmclovTuningDerivs;ideriv++)
	  res.data[icorr][ideriv].assign(T,std::nan(""));
    
    // The weight det(D^dagger*D)^(deg/2)=[det D(mass)*det D(-mass)]^(deg/2) gives
    // dS/dlambda=-deg*Re Tr[D^-1*dD/dlambda], the two signs of the twisted mass combining by
    // gamma5-hermiticity
    res.nSeaHits=nSeaHits;
    res.loops.resize(nSeaHits);
    for(int ihit=0;ihit<nSeaHits;ihit++)
      {
	fill_random_field(source,stream.getDrawer<spincolor>(),noise);
	const std::array<complex,3> traces=
	  tmclov_tuning_traces(conf,quark,residue,source,false,mixedPrecision,&res.loops[ihit]);
	for(int i=0;i<3;i++)
	  res.sea[i]-=deg*traces[i][RE]/nSeaHits;
      }
    
    return res;
  }
  
  void measure_tmclov_tuning(const EoField<quad_su3>& conf,
			     const theory_pars_t& tp,
			     const TmclovTuningMeasPars& pars,
			     const int iconf,
			     const int confCreated)
  {
    if(pars.flavour<0 or pars.flavour>=tp.nflavs())
      CRASH("tuning flavour %d not in the theory, which has %d",pars.flavour,tp.nflavs());
    
    const quark_content_t& q=
      tp.quarks[pars.flavour];
    
    if(q.discretiz!=ferm_discretiz::ROOT_TM_CLOV)
      CRASH("tuning flavour %d is not twisted clover",pars.flavour);
    
    MASTER_PRINTF("Measuring the twisted-clover tuning correlators of flavour %d, gauge configuration %d\n",pars.flavour,iconf);
    const double startTime=take_time();
    
    // The operator of the action: smeared links with the boundary phases of the flavour
    LxField<quad_su3> lxConf("tuning conf",WITH_HALO_EDGES);
    paste_eo_parts_into_lx_vector(lxConf,conf);
    add_backfield_without_stagphases_to_conf(lxConf,tp.backfield[pars.flavour]);
    
    // Independent noise for each trajectory
    const uint32_t seed=
      static_cast<uint32_t>(pars.seed)+2654435761u*static_cast<uint32_t>(iconf);
    const TmclovTuningQuark quark{q.kappa,q.mass,q.cSW};
    const TmclovTuningCorrelators corr=
      compute_tmclov_tuning_correlators(lxConf,quark,quark,pars.residue,pars.nhits,pars.nSeaHits,q.deg,pars.rnd_type,seed,pars.mixedPrecision);
    const TmclovTuningRecord record{iconf,q.kappa,q.mass,q.cSW,corr};
    
    FILE* file=open_file(pars.path,confCreated?"w":"a");
    write_tmclov_tuning_record(file,record,pars.nhits);
    close_file(file);
    
    MASTER_PRINTF("Tuning correlators measured in %lg s, discarded component %lg\n",take_time()-startTime,record.corr.discarded);
  }
  
  void write_tmclov_tuning_record(FILE* file,
				  const TmclovTuningRecord& record,
				  const int nhits)
  {
    const int T=record.corr.data[0][0].size();
    
    const auto& sea=
      record.corr.sea;
    const auto& loops=
      record.corr.loops;
    master_fprintf(file,"# conf %d kappa %.16lg mass %.16lg cSW %.16lg nhits %d discarded %.3lg sea %+.16le %+.16le %+.16le nseahits %d insertion %d nloops %zu spatvol %lld\n",
		   record.iconf,record.kappa,record.mass,record.cSW,nhits,record.corr.discarded,sea[0],sea[1],sea[2],record.corr.nSeaHits,
		   tmclovTuningInsertionTime(T),loops.size(),(long long)glbSpatVol);
    master_fprintf(file,"# t");
    for(int icorr=0;icorr<nTmclovTuningCorrs;icorr++)
      master_fprintf(file," %s d%s/dKappa d%s/dMass d%s/dcSW",
		     tmclovTuningCorrName[icorr],tmclovTuningCorrName[icorr],tmclovTuningCorrName[icorr],tmclovTuningCorrName[icorr]);
    for(size_t iloop=0;iloop<loops.size();iloop++)
      master_fprintf(file," Loop%zu",iloop);
    master_fprintf(file,"\n");
    
    for(int t=0;t<T;t++)
      {
	master_fprintf(file,"%d",t);
	for(int icorr=0;icorr<nTmclovTuningCorrs;icorr++)
	  for(int ideriv=0;ideriv<nTmclovTuningDerivs;ideriv++)
	    master_fprintf(file," %+.16le",record.corr.data[icorr][ideriv][t]);
	for(const std::vector<double>& loop : loops)
	  master_fprintf(file," %+.16le",loop[t]);
	master_fprintf(file,"\n");
      }
  }
}
