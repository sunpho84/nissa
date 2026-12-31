#include <nissa.hpp>

#define EXTERN_PROP
# include "prop.hpp"

#ifdef USE_CUDA
# include <cuda/std/complex>
#endif

#include <tuple>

namespace nissa
{
  void add_photon_field_to_conf(LxField<quad_su3>& conf,
				const double& charge)
  {
    const double alpha_em=1/137.04;
    const double e2=4*M_PI*alpha_em;
    const double e=sqrt(e2);
    
    VERBOSITY_LV2_MASTER_PRINTF("Adding backfield, for a quark of charge q=e*%lg/3\n",charge);
    
    PAR(0,locVol,
	CAPTURE(charge,e,
		TO_WRITE(conf)),
	ivol,
	{
	  for(int mu=0;mu<NDIM;mu++)
	    {
	      complex ph;
	      complex_iexp(ph,-e*(*photon_field)[ivol][mu][RE]*charge/3.0);
	      safe_su3_prod_complex(conf[ivol][mu],conf[ivol][mu],ph);
	    }
	});
  }
  
  /// Remove the field
  void rem_photon_field_to_conf(LxField<quad_su3>& conf,
				const double& charge)
  {
    add_photon_field_to_conf(conf,-charge);
  }
  
  //get a propagator inverting on "in"
  void get_qprop(LxField<spincolor>& out,
		 LxField<spincolor>& in,
		 const double& kappa,
		 const std::optional<double>& anis,
		 const double& mass,
		 const int& r,
		 const double charge,
		 const double& residue,
		 const Momentum& theta)
  {
    //rotate the source index - the propagator rotate AS the sign of mass term
    if(twisted_run>0)
      PAR(0,locVol,
	  CAPTURE(r,
		  TO_WRITE(in)),
	  ivol,
	  {
	    auto s=in[ivol];
	    safe_dirac_prod_spincolor(s,(tau3[r]==-1)?Pminus:Pplus,s);
	  });
    
    //invert
    START_TIMING(inv_time,ninv_tot);
    
    //get an intenral time
    double tin=take_time();
    
    if(free_theory and charge==0)
      {
	MASTER_PRINTF("   working in FT\n");
	
	const TmQuarkInfo qu(kappa,fabs(mass),r,theta);
	const tm_basis_t basis=WILSON_BASE;
	multiply_from_left_by_x_space_twisted_propagator_by_fft(out,in,qu,basis,false);
      }
    else
      {
	MASTER_PRINTF("   inverting explicitly, kappa: %lg\n",kappa);
	
#ifdef USE_EXTERNAL_SOLVER
	
	std::ostringstream os;
	os.precision(16);
	os<<conf_path<<"ch"<<charge;
	for(int mu=0;mu<NDIM;mu++)
	  os<<"th["<<mu<<"]"<<theta[mu];
	export_conf::confTag=os.str();
	export_conf::relyOnTag=true;
	
	// Charges and boundary phases change the operator of the same gauge configuration: within
	// the same bins the multigrid keeps its null vectors, a different bin redoing the setup
	std::ostringstream setupOs;
	setupOs<<conf_path;
	if(mgSetupChargeBin>0)
	  setupOs<<"ch"<<std::lround(charge/mgSetupChargeBin);
	if(mgSetupThetaBin>0)
	  for(int mu=0;mu<NDIM;mu++)
	    setupOs<<"th["<<mu<<"]"<<std::lround(theta[mu]/mgSetupThetaBin);
	export_conf::setupTag=setupOs.str();
#endif
	
	const LxField<quad_su3>* conf=get_updated_conf(charge,theta,*glb_conf);
	
	const AnisDopPars anisDopPars{.isAnis=anis.has_value(),.anis=anis.value_or(1.0),.wilsonTermIsAnis=(bool)anisWilsonTerm};
	
	if(clover_run)
	  inv_tmclovD_cg_eoprec(out,std::nullopt,*conf,kappa,anisDopPars,glb_cSW,mass,1000000,residue,in);
	else
	  inv_tmD_cg_eoprec(out,std::nullopt,*conf,kappa,anisDopPars,mass,1000000,residue,in);
      }
    
    VERBOSITY_LV1_MASTER_PRINTF("Solving time: %lg s\n",take_time()-tin);
    
    STOP_TIMING(inv_time);
    
    //rotate the sink index
    PAR(0,locVol,
	CAPTURE(r,
		TO_WRITE(out)),
	ivol,
	{
	  auto s=out[ivol];
	  safe_dirac_prod_spincolor(s,(tau3[r]==-1)?Pminus:Pplus,s);
	});
  }
  
  //insert the photon on the source side
  void insert_external_loc_source(LxField<spincolor>& out,
				  const LxField<spin1field>& curr,
				  const LxField<spincolor>& in,
				  const int& t,
				  const WhichDirs& dirs)
  {
    
    if(in==out) CRASH("in==out");
    
    out.reset();
    
    for(int mu=0;mu<NDIM;mu++)
      if(dirs[mu])
	PAR(0,locVol,
	    CAPTURE(t,mu,
		    TO_WRITE(out),
		    TO_READ(in),
		    TO_READ(curr)),
	    ivol,
	    {
	      if(t==-1 or glbCoordOfLoclx[ivol][0]==t)
		{
		  spincolor temp1,temp2;
		  unsafe_dirac_prod_spincolor(temp1,base_gamma[iGammaOfMu(mu)],in[ivol]);
		  unsafe_spincolor_prod_complex(temp2,temp1,curr[ivol][mu]);
		  spincolor_summ_the_prod_idouble(out[ivol],temp2,1);
		}
	    });
  }
  
  //insert a field in the current
  template <typename F>
  void insert_external_loc_source(LxField<spincolor>& out,
				  F&& currCalc,
				  const LxField<spincolor>& in,
				  const int& t)
  {
    if(in==out) CRASH("in==out");
    
    out.reset();
    
    for(int mu=0;mu<NDIM;mu++)
      PAR(0,locVol,
	  CAPTURE(t,mu,currCalc,
		  TO_WRITE(out),
		  TO_READ(in)),
	  ivol,
	  {
	    if(t==-1 or glbCoordOfLoclx[ivol][0]==t)
	      {
		spincolor temp1;
		unsafe_dirac_prod_spincolor(temp1,base_gamma[iGammaOfMu(mu)],in[ivol]);
		
		complex curr;
		currCalc(curr,ivol,mu,0.0);
		
		spincolor temp2;
		unsafe_spincolor_prod_complex(temp2,temp1,curr);
		spincolor_summ_the_prod_idouble(out[ivol],temp2,1);
	      }
	  });
  }
  
  //insert the external source
  void insert_external_source(LxField<spincolor>& out,
			      const LxField<quad_su3>& conf,
			      const LxField<spin1field>& curr,
			      const LxField<spincolor>& ori,
			      const int& t,
			      const int& r,
			      const WhichDirs& dirs,
			      const int loc)
  {
    if(loc) insert_external_loc_source(out,curr,ori,t,dirs);
    else
      if(twisted_run>0) insert_tm_external_source(out,conf,curr,ori,r,dirs,t);
      else              insert_Wilson_external_source(out,conf,curr,ori,dirs,t);
  }
  
  //insert the external source
  template <typename F>
  void insert_external_source(LxField<spincolor>& out,
			      const LxField<quad_su3>& conf,
			      F&& currCalc,
			      const LxField<spincolor>& ori,
			      const int& t,
			      const int& r,
			      const int& loc)
  {
    if(loc) insert_external_loc_source(out,currCalc,ori,t);
    else
      if(twisted_run>0) insert_tm_external_source(out,conf,currCalc,ori,r,t);
      else              insert_Wilson_external_source(out,conf,currCalc,ori,t);
  }
  
  //insert the tadpole
  void insert_tadpole(LxField<spincolor>& out,
		      const LxField<quad_su3>& conf,
		      const LxField<spincolor>& ori,
		      const int& t,
		      const int& r)
  {
    if(twisted_run>0)
      insert_tm_tadpole(*loop_source,conf,ori,r,tadpole,t);
    else
      insert_Wilson_tadpole(*loop_source,conf,ori,tadpole,t);
  }
  
  ///Test of Eq. 61 of 1904.08731
  void testLeptonLoop(const double& mass,
		      const double& kappa,
		      const Momentum& theta,
		      const double& residue)
  {
    dirac_matr g0umg5{.pos{2,3,0,1},.entr{{-2.0},{-2.0}}};
    TmQuarkInfo lep(kappa_of_m0(mass),0.0,0,theta);
    
    spinspin projMu;
    auto lep2=lep;
    for(int i=0;i<4;i++)
      lep2.bc[i]*=-1;
    twisted_on_shell_operator_of_imom(projMu,lep2,0,/*tilded*/false,-1,tm_basis_t::WILSON_BASE); // Final state has negative energy in the projector
    
    spinspin projNu;
    naive_massless_on_shell_operator_of_imom(projNu,lep.bc,0,-1); // Same
    
    spinspin prop;
    spinspin_put_to_id(prop);
    safe_spinspin_prod_dirac(prop,prop,g0umg5);
    safe_spinspin_prod_spinspin(prop,prop,projNu);
    safe_spinspin_prod_dirac(prop,prop,g0umg5);
    safe_spinspin_prod_spinspin(prop,prop,projMu);
    
    complex c;
    trace_spinspin_with_dirac(c,prop,base_gamma[0]);
    
    const double Elep=
      tm_quark_energy(lep,0);
    
    double aptilde=0;
    for(int i=1;i<4;i++)
      aptilde+=sqr(sin(M_PI*lep.bc[i]/glbSize[i]));
    aptilde=sqrt(aptilde);
    
    MASTER_PRINTF("%.16lg %.16lg\n",c[0],c[1]);
    
    const double d=
      8*aptilde*(sinh(Elep)-aptilde);
    MASTER_PRINTF("expected: %.16lg\n",d);
  }
  
  /// Insert the lepton loop
  LxField<spin1field> getLeptonLoop(const double& mass,
				    const double& kappa,
				    const Momentum& theta,
				    const double& residue)
  {
    //testLeptonLoop(mass,kappa,theta,residue);
    
    const int rho=
      round(kappa);
    
    const int tWall=
      round(residue);
    
    if(fabs(kappa-rho)>1e-15)
      CRASH("please use kappa to specify the rho index");
    
    if(rho<0 or rho>15)
      CRASH("please pass rho using integer kappa in the range [0-15]");
    
    if(fabs(tWall-residue)>1e-15)
      CRASH("please use residue to specify twall");
    
    if(tWall<0 or tWall>=glbSize[0])
      CRASH("please pass twall using integr residue in the range [0-%d]",glbSize[0]-1);
    
    LxField<complex> ph("ph");
    
    /// Modification of eq.47 of 1904.08731
    TmQuarkInfo lep(kappa_of_m0(mass),0.0,0,theta);
    const double Elep=
      tm_quark_energy(lep,0);
    
    double aptilde=0;
    for(int mu=1;mu<NDIM;mu++)
	aptilde+=sqr(sin(M_PI*theta[mu]/glbSize[mu]));
    aptilde=sqrt(aptilde);
    
    /// Eq. 61 of 1904.08731
    const double lepTens=
      8*aptilde*(sinh(Elep)-aptilde);
    
    MASTER_PRINTF("Elep: %.16lg\n",Elep);
    MASTER_PRINTF("APtilde: %.16lg\n",aptilde);
    MASTER_PRINTF("Leptonic tensor: %.16lg\n",lepTens);
    
    /// Stored origin of the cached lep loops
    static Coords cachedOriCoords;
    
    /// Detect if it is a new origin
    bool isNewOri{false};
    for(int mu=0;mu<NDIM;mu++)
      isNewOri|=cachedOriCoords[mu]!=oriCoords[mu];
    
    cachedOriCoords=oriCoords;
    
    // Clear the loops if new origin
    if(isNewOri)
      {
	MASTER_PRINTF("New origin detected, either new hit or new conf, clearing the lep loops\n");
	cachedLepLoops.clear();
      }
    
    /// Finds the loop field or instantiates a new one
    auto [_lepLoop,hasCreated]=
      cachedLepLoops.try_emplace(LepLoopTag{.mass=mass,.rho=rho,.theta=theta,.tWall=tWall},"lepLoop",WITH_HALO);
    
    MASTER_PRINTF("Lepton loop for mass %lg, rho %d, theta{%lg,%lg,%lg}, twall %d found: %d\n",mass,rho,theta[1],theta[2],theta[3],tWall,not hasCreated);
    
    /// Take reference to the created or found loop
    LxField<spin1field>& lepton_loop=
      _lepLoop->second;
    
    if(not hasCreated)
      {
	MASTER_PRINTF(" Skipping loop creation\n");
	
	return lepton_loop;
      }
    else
      MASTER_PRINTF(" Creating the loop\n");
    
    // Go to momentum space adding the twisted phase of the source and sink
    PAR(0,
	locVol,
	CAPTURE(Elep,
		tWall,
		theta,
		TO_WRITE(ph)),
	site,
	{
	  const int tsite=
	    rel_coord_of_loclx(site,0);
	  
	  const double e=
	    exp(Elep*fabs(tWall-tsite));
	  
	  double ps=0.0;
	  for(int i=1;i<NDIM;i++)
	    ps+=theta[i]*rel_coord_of_loclx(site,i)*M_PI/glbSize[i];
	  
	  ph[site][RE]=e*cos(ps)*(tWall>tsite);
	  ph[site][IM]=e*sin(-ps)*(tWall>tsite);
	});
    fft4d(ph,allDirs,-1,0);
    
    auto lepOthVerse=lep;
    for(int i=0;i<4;i++)
      lepOthVerse.bc[i]*=-1;
    
    spinspin projMu;
    twisted_on_shell_operator_of_imom(projMu,lepOthVerse,0,/*tilded*/false,-1,tm_basis_t::WILSON_BASE); // Final state has negative energy in the projector
    
    spinspin projNu;
    naive_massless_on_shell_operator_of_imom(projNu,lep.bc,0,-1); // Same
    
    PAR(0,
	locVol,
	CAPTURE(lep,
		rho,
		projMu,
		projNu,
		g0umg5=dirac_matr{.pos{2,3,0,1},.entr{{-2.0},{-2.0}}}, // Weak current at rest
		TO_WRITE(lepton_loop),
		TO_READ(ph)),
	iMom,
	{
	  spinspin prop;
	  mom_space_twisted_propagator_of_imom(prop,lep,iMom,tm_basis_t::WILSON_BASE);
	  safe_spinspin_prod_dirac(prop,prop,base_gamma[rho]);
	  safe_spinspin_prod_spinspin(prop,prop,projNu);
	  safe_spinspin_prod_dirac(prop,prop,g0umg5);
	  safe_spinspin_prod_spinspin(prop,prop,projMu);
	  
	  for(int nu=0;nu<NDIM;nu++)
	    {
	      complex c;
	      trace_spinspin_with_dirac(c,prop,base_gamma[iGammaOfMu(nu)]);
	      unsafe_complex_prod(lepton_loop[iMom][nu],c,ph[iMom]);
	    }
	});
    
    // Go back to x space
    fft4d(lepton_loop,allDirs,+1,1);
    
    multiply_by_tlSym_gauge_propagator(lepton_loop,lepton_loop,photon);
    
    return lepton_loop;
  }
  
  std::pair<int,bool> translateArgForN(const double _i)
  {
    if(_i<0 or _i>=8)
      CRASH("unacceptable value %lg for i, must be in the range [0,8)",_i);
    
    const int ri=
      round(_i);
    
    const int i=ri%4;
    const bool conj=(ri>=4);
    
    return {i,conj};
  }
  
  /// Insert the neutrino projected propagator
  LxField<complex> getNPP(const double& _i)
  {
    TmQuarkInfo lep(kappa_of_m0(0),0.0,0,{});
    lep.bc[0]=0.0;
    
    /// Stored origin of the cached NPhoton
    static Coords cachedOriCoords;
    
    /// Detect if it is a new origin
    bool isNewOri{false};
    for(int mu=0;mu<NDIM;mu++)
      isNewOri|=cachedOriCoords[mu]!=oriCoords[mu];
    
    cachedOriCoords=oriCoords;
    
    // Clear the NP if new origin
    if(isNewOri)
      {
	MASTER_PRINTF("New origin detected, either new hit or new conf, clearing the NPP\n");
	cachedNeutrinoProp.reset();
      }
    
    /// Finds the NP field or instantiates a new one
    if(not cachedNeutrinoProp)
      {
	LxField<spinspin>& neutrinoProp=cachedNeutrinoProp.emplace("NeutrinoProp");
	
	MASTER_PRINTF("Neutrino prop not found, creating\n");
	
	// Identity at the origin, written where the field lives
	LxField<spinspin> tmp("tmp");
	PAR(0,locVol,
	    CAPTURE(TO_WRITE(tmp),
		    gOri=glblxOfCoord(oriCoords)),
	    site,
	    {
	      spinspin_put_to_diag_double(tmp[site],gOri==glblxOfLoclx[site]);
	    });
	
	multiply_from_left_by_x_space_twisted_propagator_by_fft(neutrinoProp,tmp,lep,tm_basis_t::WILSON_BASE,false);
      }
    
    /// Identify the part of the trace to be taken
    const auto [i,conj]=translateArgForN(_i);
    
    const int alpha=((i<2)?2:3);
    const int beta=((i%2)?1:0);
    LxField<complex> NPP("NPP");
    
    MASTER_PRINTF("Preparing NPP for argument %lg, rounded to %d, alpha: %d, beta: %d, conj: %d\n",_i,i,alpha,beta,conj);
    
#define COPY_OR_CONJ(ACT)					\
    PAR(0,							\
	  locVol,						\
	  CAPTURE(alpha,					\
		  beta,						\
		  TO_WRITE(NPP),				\
		  NP=cachedNeutrinoProp->getReadable()),	\
	  site,							\
	  {							\
	    complex_##ACT(NPP[site],NP[site][alpha][beta]);	\
	  })
    
    if(conj)
      COPY_OR_CONJ(conj);
    else
      COPY_OR_CONJ(copy);
    
#undef COPY_OR_CONJ
    
    return NPP;
  }
  
  /// Insert the lepton loop
  LxField<spin1field> getNET(const double bareMass,
			     const double& _i)
  {
    constexpr std::array<double,2> r{-1.0,+1.0};
    
    /// Identify the part of the trace to be taken
    const auto [i,conj]=translateArgForN(_i);
    
    const int alpha=((i<2)?2:3);
    const int beta=((i%2)?1:0);
    
    MASTER_PRINTF("Preparing NET for argument %lg, rounded to %d, alpha: %d, beta: %d, conj: %d\n",_i,i,alpha,beta,conj);
    
    /// Result to be returned
    LxField<spin1field> l("l",WITH_HALO);
    l.reset();
    
    /// Kinematic invariants
    const double poleMass=2*asinh(bareMass/2);
    const double M=sinh(poleMass);
    
    /// Build bareMass+gamma_0*M
    spinspin mMatr{};
    spinspin_dirac_summ_the_prod_double(mMatr,base_gamma[0],bareMass);
    spinspin_dirac_summ_the_prod_double(mMatr,base_gamma[4],M);
    
    /// Builds bareMass+gamma_0*M+I*r*gamma_5
    std::array<spinspin,2> mMatrR;
    for(int iR=0;iR<2;iR++)
      {
	spinspin_copy(mMatrR[iR],mMatr);
	spinspin_dirac_summ_the_prod_idouble(mMatrR[iR],base_gamma[5],r[iR]*bareMass*bareMass/2);
      }
    
    PAR(0,
	locVol,
	CAPTURE(photon=nissa::photon,
		alpha,
		beta,
		bareMass,
		poleMass,
		r,
		mMatr,
		mMatrR,
		TO_WRITE(l)),
	imom,
	{
	  // Exclude photon zero modes before evaluating the on-shell lepton pole
	  if(photon.isNonZeroMode(imom))
	    {
	      /// On GPU we need to use specific implementation of complex to support complex trigonometry
	      using Compl=
#ifdef USE_CUDA
		cuda::std::complex<double>
#else
		std::complex<double>
#endif
		;
	      
	      /// Photon momentum k is indexed by imom
	      /// External lepton has imaginary momentum l=({0.0,I*MPole},0,0,0)
	      /// Momentum entering the propagtor: p=l-k
	      const Compl l0{0.0,poleMass};
	      MyArray<Compl,NDIRAC> p;
	      for(int mu=0;mu<NDIM;mu++)
		p[mu]=Compl{-2.0*glbCoordOfLoclx[imom][mu]*M_PI/glbSize[mu],0.0};
	      p[0]+=l0;
	      
	      Compl p2tilde{};
	      Compl p2hat{};
	      Compl ptilde[4];
	      for(int mu=0;mu<NDIM;mu++)
		{
		  const Compl phat=2.0*sin(p[mu]/2.0);
		  ptilde[mu]=sin(p[mu]);
		  p2tilde+=ptilde[mu]*ptilde[mu];
		  p2hat+=phat*phat;
		}
	      
	      const Compl Ap=p2hat/2.0;
	      
	      /// Propagator denominator
	      const Compl den=bareMass*bareMass+Ap*Ap+p2tilde;
	      
	      /// Holds the sum over the two r
	      std::array<spinspin,NDIM> rSum{};
	      for(int iR=0;iR<2;iR++)
		{
		  /// Lepton propagator
		  spinspin prop;
		  
		  /// Part of the propagator proportional to identity
		  const Compl c0=bareMass/den;
		  spinspin_put_to_diag_complex(prop,*(complex*)&c0);
		  
		  for(int mu=0;mu<NDIM;mu++)
		    {
		      /// Sum -I*ptilde*gamma_mu
		      const Compl cmu=-Compl{0.0,1.0}*ptilde[mu]/den;
		      spinspin_dirac_summ_the_prod_complex(prop,base_gamma[iGammaOfMu(mu)],*(complex*)&cmu);
		    }
		  
		  /// Combine with -I*r*Ap*gamma_5
		  const Compl c5=-Compl{0.0,1.0}*r[iR]*Ap/den;
		  spinspin_dirac_summ_the_prod_complex(prop,base_gamma[5],*(complex*)&c5);
		  
		  /// Average of the momentum of the lepton before and after the interaction
		  MyArray<Compl,NDIRAC> q;
		  for(int mu=0;mu<NDIM;mu++)
		    q[mu]=p[mu]/2.0;
		  q[0]+=l0/2.0;
		  
		  for(int mu=0;mu<NDIM;mu++)
		    {
		      const Compl c=cos(q[mu]);
		      const Compl rs=r[iR]*sin(q[mu]);
		      
		      /// Current vertex in dir mu: cos(q_\mu)*gamma_\mu+r*sin(q_\mu)*gamma_5
		      spinspin V{};
		      spinspin_dirac_summ_the_prod_complex(V,base_gamma[iGammaOfMu(mu)],*(complex*)&c);
		      spinspin_dirac_summ_the_prod_complex(V,base_gamma[5],*(complex*)&rs);
		      spinspin_prodassign_idouble(V,1.0);
		      
		      /// Multiply the propagator by the vector current, then include the matrix projecting on the r-valued lepton
		      spinspin tmp;
		      safe_spinspin_prod_spinspin(tmp,prop,V);
		      spinspin_summ_the_spinspin_prod(rSum[mu],tmp,mMatrR[iR]);
		    }
		}
	      
	      for(int mu=0;mu<NDIM;mu++)
		{
		  // Put the final lepton propagation, already averaged over r
		  safe_spinspin_prod_spinspin(rSum[mu],rSum[mu],mMatr);
		  complex_summ_the_prod_double(l[imom][mu],rSum[mu][alpha][beta],1/(2*bareMass)/2 /*factor of 2 implementing r-average*/);
		}
	      
	      /// Multiply by the photon propagator
	      spin1prop prop;
	      mom_space_tlSym_gauge_propagator_of_imom(prop,photon,imom);
	      safe_spinspin_prod_spin(l[imom],prop,l[imom]);
	    }
	});
    
    /// Take into account the source position: x must become x-x0.
    /// Fft implements \sum_p e^ip(x+\hat{\mu}/2) A_\mu(p), so we
    /// incorporate e^-ipx0 before the call
    PAR(0,locVol,
	CAPTURE(TO_WRITE(l)),imom,
	{
	  double arg=0;
	  for(int mu=0;mu<NDIM;mu++)
	    arg+=double(glbCoordOfLoclx[imom][mu])*oriCoords[mu]/glbSize[mu];
	  arg*=-2.0*M_PI;
	  
	  const complex ph={cos(arg),sin(arg)};
	  for(int mu=0;mu<NDIM;mu++)
	    complex_prodassign(l[imom][mu],ph);
	});
    
    constexpr Momentum bc{};
    pass_spin1field_from_mom_to_x_space(l,l,bc,1/* sink of the photon propagator */,1 /* put the field in the middle of the link, i.e put e^ip/2*/);
    
    if(conj)
      PAR(0,
	  locVol,
	  CAPTURE(TO_WRITE(l)),
	  site,
	  {
	    for(int mu=0;mu<NDIM;mu++)
	      l[site][mu][IM]=-l[site][mu][IM];
	  });
    
    return l;
  }
  
  //phase the propagator
  void multByScalar(LxField<spincolor>& out,
		    const LxField<complex>& sc,
		    const LxField<spincolor>& ori,
		    const int& t)
  {
    out.reset();
    PAR(0,locVol,
	CAPTURE(t,
		TO_WRITE(out),
		TO_READ(sc),
		TO_READ(ori)),
	ivol,
	{
	  //put the phase
	  if(t==-1 or glbCoordOfLoclx[ivol][0]==t)
	    unsafe_spincolor_prod_complex(out[ivol],ori[ivol],sc[ivol]);
	});
  }
  
  //insert the conserved current
  void insert_conserved_current(LxField<spincolor>& out,
				const LxField<quad_su3>& conf,
				const LxField<spincolor>& ori,
				const int& t,
				const int& r,
				const WhichDirs& dirs)
  {
    if(twisted_run>0) insert_tm_conserved_current(*loop_source,conf,ori,r,dirs,t);
    else              insert_Wilson_conserved_current(*loop_source,conf,ori,dirs,t);
  }
  
  //smear the propagator
  template <typename T>
  void smear_prop(LxField<spincolor>& out,
		  const LxField<quad_su3>& conf,
		  const LxField<spincolor>& ori,
		  const int& t,
		  const T& kappa,
		  const int& nlevels)
  {
    
    //nb: the smearing radius is given by
    //a*sqrt(2*n*kappa/(1+6*kappa))
    
    START_TIMING(sme_time,nsme_tot);
    
    gaussian_smearing(out,ori,conf,kappa,nlevels);
    select_propagator_timeslice(out,out,t);
    
    STOP_TIMING(sme_time);
  }
  
  //phase the propagator
  void phase_prop(LxField<spincolor>& out,
		  const LxField<spincolor>& ori,
		  const int& t,
		  const Momentum& th)
  {
    
    // for(int mu=1;mu<NDIM;mu++)
    //   if(fabs((int)(th[mu]/2)-th[mu]/2)>1e-10)
    // 	CRASH("Error: phase %lg must be an even integer",th[mu]);
    
    out.reset();
    PAR(0,locVol,
	CAPTURE(t,th,
		TO_WRITE(out),
		TO_READ(ori)),
	ivol,
	{
	  //compute x*p
	  double arg=0.0;
	  for(int mu=1;mu<NDIM;mu++)
	    arg+=M_PI*th[mu]*rel_coord_of_loclx(ivol,mu)/glbSize[mu]; //N.B: valid only if source is on origin...
	  
	  //compute exp(ip)
	  complex factor;
	  complex_iexp(factor,arg);
	  
	  //put the phase
	  if(t==-1 or glbCoordOfLoclx[ivol][0]==t)
	    unsafe_spincolor_prod_complex(out[ivol],ori[ivol],factor);
	});
  }
  
  //backward flow the propagator
  void back_flow_prop(LxField<spincolor>& out,
		      const LxField<quad_su3>& conf,
		      const LxField<spincolor>& ori,
		      const int& t,
		      const double& dt,
		      const int& nflows)
  {
    
    START_TIMING(bflw_time,nbflw_tot);
    
    //the flown conf
    LxField<quad_su3> flown_conf("flown_conf",WITH_HALO_EDGES);
    flown_conf=conf;
    
    //the recursive flower, need to cache backward integration
    Wflow_pars_t Wf;
    Wf.nflows=nflows;
    Wf.dt=dt;
    recursive_Wflower_t recu(Wf,flown_conf);
    
    //the adjoint flower needed for fermionic source
    fermion_adjoint_flower_t<spincolor> adj_ferm_flower(dt,allOtherDirs[0]);
    
    //at each step it goes from iflow+1 to iflow
    select_propagator_timeslice(out,ori,t);
    for(int iflow=nflows-1;iflow>=0;iflow--)
      {
	//update conf to iflow
	double t=dt*iflow;
	MASTER_PRINTF(" flow back to %d/%d, t %lg\n",iflow,nflows,t);
	recu.update(iflow);
	
	//make the flower generate the intermediate step between iflow and iflow+1
	adj_ferm_flower.generate_intermediate_steps(flown_conf);
	
	adj_ferm_flower.flow_fermion(out);
      }
    
    STOP_TIMING(bflw_time);
  }
  
  //flow the propagator
  void flow_prop(LxField<spincolor>& out,
		 const LxField<quad_su3>& conf,
		 const LxField<spincolor>& ori,
		 const int& t,
		 const double& dt,
		 const int& nflows)
  {
    
    START_TIMING(flw_time,nflw_tot);
    
    //the flown conf
    LxField<quad_su3> flown_conf("flown_conf",WITH_HALO_EDGES);
    flown_conf=conf;
    
    //the flower, need to cache integration
    fermion_flower_t<spincolor,4> ferm_flower(dt,allOtherDirs[0]);
    
    select_propagator_timeslice(out,ori,t);
    for(int iflow=0;iflow<=nflows;iflow++)
      {
	//update conf to iflow
	double t=dt*iflow;
	MASTER_PRINTF(" flow forward to %d/%d, t %lg, initial plaquette: %.16lg\n",iflow,nflows,t,global_plaquette_lx_conf(flown_conf));
	
	//make the flower generate the intermediate step between iflow-1 and iflow
	ferm_flower.generate_intermediate_steps(flown_conf);
	ferm_flower.flow_fermion(out);
	ferm_flower.prepare_for_next_flow(flown_conf);
      }
    
    STOP_TIMING(flw_time);
  }
  
  void build_source(LxField<spincolor>& out,
		    const std::vector<source_term_t>& source_terms,
		    const int& isou)
  {
    MASTER_PRINTF("Creating the source\n");
    
    out.reset();
    
    for(auto& c : source_terms)
      {
	complex coef={c.second.first,c.second.second};
	decltype(auto) p=Q[c.first][isou].getSurelyReadableOn<defaultMemorySpace>();
	
	
	PAR(0,locVol,
	    CAPTURE(coef,
		    TO_WRITE(out),
		    TO_READ(p)),
	    ivol,
	    {
	      spincolor_summ_the_prod_complex(out[ivol],p[ivol],coef);
	    });
      }
    
    MASTER_PRINTF("Source created\n");
  }
  
  void generate_photon_source(LxField<spin1field>& photon_eta,
			      const bool& skip)
  {
    auto source_filler=field_rng_stream.getDrawer<spin1field>();
    if(skip)
      return ;
    
    fill_random_field(photon_eta,source_filler,RND_Z4);
  }
  
  //multiply for the Dirac operator
  void mult_by_Dop(LxField<spincolor>& out,
		   const LxField<spincolor>& in,
		   const double kappa,
		   const std::optional<double>& anis,
		   const double mass,
		   const int r,
		   const double& charge,
		   const Momentum& theta)
  {
    LxField<spincolor> tmp("tmp",WITH_HALO);
    
    //rotate the source index - the dirac operator rotate opposite of the mass term
    if(twisted_run>0)
      PAR(0,locVol,
	  CAPTURE(r,
		  TO_WRITE(tmp),
		  TO_READ(in)),
	  ivol,
	  {
	    safe_dirac_prod_spincolor(tmp[ivol],(tau3[r]==+1)?Pminus:Pplus,in[ivol]);
	  });
    else tmp=in;
    
    LxField<quad_su3>& conf=
      *get_updated_conf(charge,theta,*glb_conf);
    
    const AnisDopPars anisDopPars{.isAnis=anis.has_value(),.anis=anis.value_or(1.0),.wilsonTermIsAnis=(bool)anisWilsonTerm};
    
    if(clover_run)
      {
	LxField<clover_term_t> Cl("Cl");
	clover_term(Cl,glb_cSW,conf);
	apply_tmclovQ(out,conf,kappa,anisDopPars,Cl,mass,tmp);
      }
    else
      apply_tmQ(out,conf,kappa,anisDopPars,mass,tmp);
    
    PAR(0,locVol,
	CAPTURE(TO_WRITE(out)),
	ivol,
	{
	  safe_dirac_prod_spincolor(out[ivol],base_gamma[5],out[ivol]);
	});
    
    //rotate the sink index
    if(twisted_run>0)
      PAR(0,locVol,
	  CAPTURE(r,
		  TO_WRITE(out)),
	  ivol,
	  {
	    safe_dirac_prod_spincolor(out[ivol],(tau3[r]==+1)?Pminus:Pplus,out[ivol]);
	  });
  }
  
  /// Choose a single position
  void select_position(LxField<spincolor>& out,
		       const LxField<spincolor>& ori,
		       const int& pos)
  {
    const Coords g=
      glbCoordOfGlblx(pos);
    
    PAR(0,locVol,
	CAPTURE(g,
		TO_WRITE(out),
		TO_READ(ori)),
	ivol,
	{
	  bool mask=true;
	  for(int mu=0;mu<NDIM;mu++)
	    mask&=rel_coord_of_loclx(ivol,mu)==g[mu];
	  
	  spincolor_prod_double(out[ivol],ori[ivol],mask);
	});
  }
  
  /// Choose a single spin index s
  void select_spin(LxField<spincolor>& out,
		   const LxField<spincolor>& ori,
		   const int& s)
  {
    PAR(0,locVol,
	CAPTURE(s,
		TO_WRITE(out),
		TO_READ(ori)),
	ivol,
	{
	  for(int id=0;id<NDIRAC;id++)
	    color_prod_double(out[ivol][id],ori[ivol][id],id==s);
	});
  }
  
  /// Choose a single color index c
  void select_color(LxField<spincolor>& out,
		    const LxField<spincolor>& ori,
		    const int& c)
  {
    PAR(0,locVol,
	CAPTURE(c,
		TO_WRITE(out),
		TO_READ(ori)),
	ivol,
	{
	  for(int id=0;id<NDIRAC;id++)
	    for(int ic=0;ic<NCOL;ic++)
	      complex_prod_double(out[ivol][id][ic],ori[ivol][id][ic],ic==c);
	});
  }
  
  enum class BwFw {BW,FW};
  
  CUDA_HOST_AND_DEVICE
  double HeavyTheta(const int x)
  {
    return ((x>=0)+(x>0))/2.0;
  }
  
  //generate a sequential source
  void generate_source(insertion_t inser,char *ext_field_path,double mass,int r,double charge,double kappa,const Momentum& kappa_asymm,const std::optional<double>& anis,const Momentum& theta,const double& residue,std::vector<source_term_t>& source_terms,int isou,int t)
  {
    source_time-=take_time();
    
    int rel_t=t;
    if(rel_t!=-1)
      rel_t=(t+oriCoords[0])%glbSize[0];
    
    LxField<quad_su3> *conf;
    switch(inser)
      {
      case SMEARING:
      case ANYSM:
	LxField<quad_su3>* ext_conf;
	
	if(ape_smeared_conf)
	  ext_conf=ape_smeared_conf;
	else
	  ext_conf=glb_conf;
	conf=get_updated_conf(0.0,theta,*ext_conf);
	
	break;
      case LEP_LOOP:
	
	conf=get_updated_conf(charge,{},*glb_conf);
	
	break;
      default:
	
	conf=get_updated_conf(charge,theta,*glb_conf);
	}
    
    LxField<spincolor> ori("ori",WITH_HALO);
    build_source(ori,source_terms,isou);
    
    LxField<spin1field> *ext_field=nullptr;
    if(inser==EXT_FIELD)
      {
	const std::string path=combine("%s/%s",outfolder,ext_field_path);
	ext_field=new LxField<spin1field>("ext_field",WITH_HALO);
	ReadWriteRealVector<spin1field,defaultSpaceTimeLayout,defaultMemorySpace> r(*ext_field,ext_field_path);
	r.read();
      }
    
    /// Function to insert the virtual photon emission projection
    auto vphotonInsertCurr=
      [mass,theta](const BwFw bwFw,const int nu)
    {
      gauge_info insPhoton;
      insPhoton.which_gauge=photon.which_gauge;
      insPhoton.bc[0]=0;
      for(int mu=1;mu<NDIM;mu++)
	insPhoton.bc[mu]=theta[mu];
      insPhoton.c1=WILSON_C1;
      insPhoton.zms=photon.zms;
      
      const double Eg=gluon_energy(insPhoton,mass,0);
      
      return
	[bwFw,nu,Eg,theta] CUDA_HOST_AND_DEVICE(complex ph,
						const int ivol,
						const int mu,
						const double fwbw_phase)
      {
	const double a=-3*0.5*fwbw_phase*M_PI*theta[mu]/glbSize[mu];
	
	complex_iexp(ph,a);
	complex_prodassign_idouble(ph,-1.0);
	
	if(mu==nu)
	  {
	    const int TH=glbSize[0]/2;
	    const int t=(glbSize[0]+glbCoordOfLoclx[ivol][0]-oriCoords[0])%glbSize[0];
	    
	    const double f1= //eq.3.8 of reph.pdf
	      (bwFw==BwFw::BW)?
	      exp(-(TH+t)*Eg):
	      exp(-(TH-t)*Eg);
	    
	    const double f2=
	      (bwFw==BwFw::BW)?
	      exp((TH-t)*Eg):
	      exp(-(3*TH-t)*Eg);
	    
	    const double h1=HeavyTheta(TH-t);
	    const double h2=HeavyTheta(t-TH);
	    
	    complex_prodassign_double(ph,h1*f1+h2*f2);
	  }
	else
	  complex_put_to_zero(ph);
      };
    };
    
    /// Function to insert the bw or fw conserved current
    auto bwFwInsertCurr=
      [](const BwFw bwFw,
	 const int nu)
    {
      return
	[bwFw,nu] CUDA_HOST_AND_DEVICE(complex ph,
				       const int ivol,
				       const int mu,
				       const double fwbw_phase)
      {
	  complex_put_to_real(ph,(mu==nu and not (fwbw_phase<0 xor bwFw==BwFw::FW)));
      };
    };
    
    MASTER_PRINTF("Inserting r: %d\n",r);
    LxField<spincolor>& loop_source=
      *nissa::loop_source;
    
    switch(inser)
      { //warning, not all insertions use properly rel_t
      case PROP:
      case SCALAR:prop_multiply_with_gamma(loop_source,0,ori,rel_t);break;
      case PSEUDO:prop_multiply_with_gamma(loop_source,5,ori,rel_t);break;
      case GAMMA:prop_multiply_with_gamma(loop_source,r,ori,rel_t);break;
      case COLOR:prop_multiply_with_color_delta(loop_source,r,ori,rel_t);break;
      case PHOTON:insert_external_source(loop_source,*conf,*photon_field,ori,rel_t,r,allDirs,loc_hadr_curr);break;
      case PHOTON0:insert_external_source(loop_source,*conf,*photon_field,ori,rel_t,r,onlyDir[0],loc_hadr_curr);break;
      case PHOTON1:insert_external_source(loop_source,*conf,*photon_field,ori,rel_t,r,onlyDir[1],loc_hadr_curr);break;
      case PHOTON2:insert_external_source(loop_source,*conf,*photon_field,ori,rel_t,r,onlyDir[2],loc_hadr_curr);break;
      case PHOTON3:insert_external_source(loop_source,*conf,*photon_field,ori,rel_t,r,onlyDir[3],loc_hadr_curr);break;
      case VBHOTON0:insert_external_source(loop_source,*conf,vphotonInsertCurr(BwFw::BW,0),ori,rel_t,r,loc_hadr_curr);break;
      case VBHOTON1:insert_external_source(loop_source,*conf,vphotonInsertCurr(BwFw::BW,1),ori,rel_t,r,loc_hadr_curr);break;
      case VBHOTON2:insert_external_source(loop_source,*conf,vphotonInsertCurr(BwFw::BW,2),ori,rel_t,r,loc_hadr_curr);break;
      case VBHOTON3:insert_external_source(loop_source,*conf,vphotonInsertCurr(BwFw::BW,3),ori,rel_t,r,loc_hadr_curr);break;
      case VPHOTON0:insert_external_source(loop_source,*conf,vphotonInsertCurr(BwFw::FW,0),ori,rel_t,r,loc_hadr_curr);break;
      case VPHOTON1:insert_external_source(loop_source,*conf,vphotonInsertCurr(BwFw::FW,1),ori,rel_t,r,loc_hadr_curr);break;
      case VPHOTON2:insert_external_source(loop_source,*conf,vphotonInsertCurr(BwFw::FW,2),ori,rel_t,r,loc_hadr_curr);break;
      case VPHOTON3:insert_external_source(loop_source,*conf,vphotonInsertCurr(BwFw::FW,3),ori,rel_t,r,loc_hadr_curr);break;
      case PHOTON_PHI:insert_external_source(loop_source,*conf,*photon_phi,ori,rel_t,r,allDirs,loc_hadr_curr);break;
      case PHOTON_ETA:insert_external_source(loop_source,*conf,*photon_eta,ori,rel_t,r,allDirs,loc_hadr_curr);break;
      case TADPOLE:insert_tadpole(loop_source,*conf,ori,rel_t,r);break;
      case CVEC:insert_conserved_current(loop_source,*conf,ori,rel_t,r,allDirs);break;
      case CVEC0:insert_conserved_current(loop_source,*conf,ori,rel_t,r,onlyDir[0]);break;
      case CVECBW0:insert_external_source(loop_source,*conf,bwFwInsertCurr(BwFw::BW,0),ori,rel_t,r,loc_hadr_curr);break;
      case CVECFW0:insert_external_source(loop_source,*conf,bwFwInsertCurr(BwFw::FW,0),ori,rel_t,r,loc_hadr_curr);break;
      case CVEC1:insert_conserved_current(loop_source,*conf,ori,rel_t,r,onlyDir[1]);break;
      case CVEC2:insert_conserved_current(loop_source,*conf,ori,rel_t,r,onlyDir[2]);break;
      case CVEC3:insert_conserved_current(loop_source,*conf,ori,rel_t,r,onlyDir[3]);break;
      case EXT_FIELD:insert_external_source(loop_source,*conf,*ext_field,ori,rel_t,r,allDirs,loc_hadr_curr);break;
      case SMEARING:smear_prop(loop_source,*conf,ori,rel_t,kappa,r);break;
      case ANYSM:smear_prop(loop_source,*conf,ori,rel_t,kappa_asymm,r);break;
      case WFLOW:flow_prop(loop_source,*conf,ori,rel_t,kappa,r);break;
      case BACK_WFLOW:back_flow_prop(loop_source,*conf,ori,rel_t,kappa,r);break;
      case PHASING:phase_prop(loop_source,ori,rel_t,theta);break;
      case DIROP:mult_by_Dop(loop_source,ori,kappa,anis,mass,r,charge,theta);break;
      case DEL_POS:select_position(loop_source,ori,r);break;
      case DEL_SPIN:select_spin(loop_source,ori,r);break;
      case DEL_COL:select_color(loop_source,ori,r);break;
      case LEP_LOOP:insert_external_source(loop_source,*conf,getLeptonLoop(mass,kappa,theta,residue),ori,rel_t,r,allDirs,loc_hadr_curr);break;
      case NET:insert_external_source(loop_source,*conf,getNET(mass,kappa),ori,rel_t,r,allDirs,loc_hadr_curr);break;
      case NPP:multByScalar(loop_source,getNPP(kappa),ori,rel_t);break;
      case COV_DER:apply_nabla_i(loop_source,ori,*conf,r,rel_t);break;
      }
    
    if(ext_field)
      delete ext_field;
    
    MASTER_PRINTF("Source norm: %.16lg\n",loop_source.norm2());
    
    source_time+=take_time();
    nsource_tot++;
  }
  
  //generate all the quark propagators
  void generate_quark_propagator(std::string& name,
				 qprop_t& q,
				 int ihit)
  {
    q.alloc_storage();
    
    //get ori_source norm2
    const std::string& first_source=q.source_terms.front().first;
    const double ori_source_norm2=q.ori_source_norm2=Q[first_source].ori_source_norm2;
    for(auto& n : q.source_terms)
      {
   	double this_source_norm2=Q[n.first].ori_source_norm2;
	if(ori_source_norm2!=this_source_norm2)
	  CRASH("first source %s has different norm2 %lg than %s, %lg",first_source.c_str(),ori_source_norm2,n.first.c_str(),this_source_norm2);
      }
    
    //write info on mass and r
    if(twisted_run) MASTER_PRINTF(" mass=%lg, r=%d, theta={%lg,%lg,%lg}\n",q.mass,q.r,q.theta[1],q.theta[2],q.theta[3]);
    else            MASTER_PRINTF(" kappa=%lg, theta={%lg,%lg,%lg}\n",q.kappa,q.theta[1],q.theta[2],q.theta[3]);
    
    //create the description of the source
    std::string source_descr;
    if(q.source_terms.size()==1)
      source_descr=first_source;
    else
      {
	source_descr="(";
	for(int i=0;i<(int)q.source_terms.size();i++)
	  {
	    source_term_t& this_source=q.source_terms[i];
	    complex c={this_source.second.first,this_source.second.second};
	    if(i>0) source_descr+="+";
	    source_descr+=this_source.first+"*("+std::to_string(c[RE])+","+std::to_string(c[IM])+")";
	  }
	source_descr+=")";
      }
    
    insertion_t insertion=q.insertion;
    MASTER_PRINTF("Generating propagator %s inserting %s on source %s\n",name.c_str(),ins_name[insertion],source_descr.c_str());
    for(int id_so=0;id_so<nso_spi;id_so++)
      for(int ic_so=0;ic_so<nso_col;ic_so++)
	{
	  int isou=so_sp_col_ind(id_so,ic_so);
	  generate_source(insertion,q.ext_field_path,q.mass,q.r,q.charge,q.kappa,q.kappa_asymm,q.anis,q.theta,q.residue,q.source_terms,isou,q.tins);
	  q[isou].initOn<defaultMemorySpace>([&name,
					      ihit,
					      id_so,
					      ic_so,
					      &q](LxField<spincolor>& sol)
	  {
	    //combine the filename
	    const std::string path=combine("%s/hit%d_prop%s_idso%d_icso%d",outfolder,ihit,name.c_str(),id_so,ic_so);
	    
	    ReadWriteRealVector<spincolor,defaultSpaceTimeLayout,defaultMemorySpace> rw(sol,path);
	    
	    //if the prop exists read it
	    if(rw.canLoad())
	      {
		MASTER_PRINTF("  loading the solution, dirac index %d, color %d\n",id_so,ic_so);
		START_TIMING(read_prop_time,nread_prop);
		rw.read();
		STOP_TIMING(read_prop_time);
	      }
	    else
	      {
		//otherwise compute it
		if(q.insertion==PROP)
		  get_qprop(sol,*loop_source,q.kappa,q.anis,q.mass,q.r,q.charge,q.residue,q.theta);
		else    *sol=*loop_source;
		
		//and store if needed
		if(q.store)
		  {
		    START_TIMING(store_prop_time,nstore_prop);
		    rw.write();
		    STOP_TIMING(store_prop_time);
		  }
		MASTER_PRINTF("  finished the calculation of dirac index %d, color %d\n",id_so,ic_so);
	      }
	  });
	}
  }
  
  /////////////////////////////////////////////// photon propagators ///////////////////////////////////////////
  
  //allocate the photon fields
  void allocate_photon_fields()
  {
    photon_eta=new LxField<spin1field>("photon_eta",WITH_HALO);
    photon_field=new LxField<spin1field>("photon_field",WITH_HALO);
    photon_phi=new LxField<spin1field>("photon_phi",WITH_HALO);
  }
  
  //free the photon fields
  void free_photon_fields()
  {
    delete photon_eta;
    delete photon_phi;
    delete photon_field;
  }
  
  //wrapper to generate a stochastic propagator
  void generate_photon_stochastic_propagator(const int& ihit)
  {
    photon_prop_time-=take_time();
    
    generate_photon_source(*photon_eta);
    
    //generate source and stochastich propagator
    MASTER_PRINTF("Generating photon stochastic propagator\n");
    multiply_by_tlSym_gauge_propagator(*photon_phi,*photon_eta,photon);
    multiply_by_sqrt_tlSym_gauge_propagator(*photon_field,*photon_eta,photon);
    
    std::vector<std::pair<std::string,LxField<spin1field>*>> name_field;
    name_field.push_back(std::make_pair("eta",photon_eta));
    name_field.push_back(std::make_pair("phi",photon_phi));
    name_field.push_back(std::make_pair("A",photon_field));
    for(auto nf=name_field.begin();nf!=name_field.end();nf++)
      {
	std::string &name=(*nf).first;
	LxField<spin1field> *ph=(*nf).second;
	
	//combine the filename
	const std::string path=
	  combine("%s/hit%d_field%s",outfolder,ihit,name.c_str());
	
	ReadWriteRealVector<spin1field,defaultSpaceTimeLayout,defaultMemorySpace> rw(*ph,path);
	
	//if asked and the file exists read it
	if(load_photons)
	  {
	    if(rw.canLoad())
	      {
		MASTER_PRINTF("  loading the photon field %s\n",name.c_str());
		START_TIMING(read_prop_time,nread_prop);
		rw.read();
		STOP_TIMING(read_prop_time);
	      }
	    else MASTER_PRINTF("  file %s not available, skipping loading\n",path.c_str());
	  }
	
	//if asked, write it
	if(store_photons)
	  {
	    MASTER_PRINTF("  storing the photon field %s\n",name.c_str());
	    START_TIMING(store_prop_time,nstore_prop);
	    rw.write();
	    STOP_TIMING(store_prop_time);
	  }
      }
    
    //invalidate internal conf
    inner_conf_valid=false;
    
    photon_prop_time+=take_time();
    nphoton_prop_tot++;
  }
  
  //put the phase of the source due to missing e(iky)
  void put_fft_source_phase(LxField<spincolor>& qtilde,
			    const double& fft_sign)
  {
    PAR(0,locVol,
	CAPTURE(fft_sign,
		TO_WRITE(qtilde)),
	imom,
	{
	  //sum_mu -sign*2*pi*p_mu*y_mu/L_mu
	  double arg=0;
	  for(int mu=0;mu<NDIM;mu++)
	    arg+=-fft_sign*2*M_PI*glbCoordOfLoclx[imom][mu]*oriCoords[mu]/glbSize[mu];
	  
	  complex f={cos(arg),sin(arg)};
	  spincolor_prodassign_complex(qtilde[imom],f);
	  
	  // spincolor_put_to_zero(qtilde[imom]);
	  // for(int mu=0;mu<4;mu++) qtilde[imom][mu][0][0]=glb_coord_of_loclx[imom][mu];
	});
  }
  
  //initialize the fft filter, once forever
  void init_fft_filter_from_range(std::vector<std::pair<fft_mom_range_t,double>>& fft_mom_range_list)
  {
    MASTER_PRINTF("Initializing fft filter\n");
    
    //file where to store output
    FILE *fout=NULL;
    const char path_list[]="mom_list.txt";
    if(not fileExists("mom_list.txt")) fout=open_file(path_list,"w");
    
    //store the list of filtered
    std::set<int> list_of_filtered;
    
    //scattering list
    all_to_all_scattering_list_t sl;
    for(auto &f : fft_mom_range_list)
      for(int vol=volOfLx(f.first.width),ifilt=0;ifilt<vol;ifilt++)
	{
	  //gets the coordinate in the filtering volume
	  Coords c=coordOfLx(ifilt,f.first.width);
	  coordsSummassign(c,f.first.offs,glbSize);
	  
	  //compute p~4/p~2^2
	  double pt2=0,pt4=0;
	  for(int mu=0;mu<NDIM;mu++)
	    {
	      double pmu=M_PI*(2*c[mu]+(mu==0)*temporal_bc)/glbSize[mu];
	      double ptmu=sin(pmu);
	      pt2+=sqr(ptmu);
	      pt4+=pow(ptmu,4.0);
	    }
	  
	  double p4_fr_p22_max=f.second;
	  if(pt4/sqr(pt2)<p4_fr_p22_max)
	    for(int imir=0;imir<pow(2,NDIM);imir++)
	      {
		//get mirrorized
		Coords cmir;
		for(int mu=0;mu<NDIM;mu++)
		  cmir[mu]=get_mirrorized_site_coord(c[mu]+(mu==0 and get_bit(imir,0) and temporal_bc==ANTIPERIODIC_BC),mu,get_bit(imir,mu));
		
		//check if not already collected
		int iglb=glblxOfCoord(cmir);
		if(list_of_filtered.find(iglb)==list_of_filtered.end())
		  {
		    //print momentum coordinates
		    if(fout)
		      {
			for(int mu=0;mu<NDIM;mu++)
			  if(cmir[mu]<glbSize[mu]/2) master_fprintf(fout,"%d ",cmir[mu]);
			  else                        master_fprintf(fout,"%d ",cmir[mu]-glbSize[mu]);
			master_fprintf(fout,"\n");
		      }
		    
		    //search where data is stored
		    const auto [wrank,iloc]=
		      getLoclxAndRankOfCoords(cmir); //the remapper will leave holes
		    if(rank==wrank) sl.push_back(std::make_pair(iloc,list_of_filtered.size()*nranks));
		    
		    list_of_filtered.insert(iglb);
		  }
	      }
	}
    
    //close file if opened
    if(fout) close_file(fout);
    
    //setup
    fft_filterer.emplace_back((int)list_of_filtered.size(),sl,std::string(""));
  }
  
  ///helper to do on master
  template <typename F,
	    typename...Args>
  auto do_on_master(F f,Args&&...args)
  {
    using R=decltype(f(std::forward<Args>(args)...));
    
    R res;
    memset((void*)&res,0,sizeof(R));
    
    if(rank==0)
      res=f(std::forward<Args>(args)...);
    MPI_Bcast(&res,sizeof(R),MPI_CHAR,0,MPI_COMM_WORLD);
    
    return res;
  }
  
  //read the list of momenta to write
  void init_fft_filterer_from_file(const char *fileout_suff,const char *filein_name)
  {
    //file where to read the list
    FILE *fin=open_file(filein_name,"r");
    auto read_int=[fin]()
      {
	int res=0;
	bool eof;
	
	eof=(fscanf(fin,"%d",&res)!=1);
	
	if(eof) res=0;
	
	return std::make_tuple(res,eof);
      };
    
    std::set<int> list_of_filtered;;
    
    all_to_all_scattering_list_t sl;
    bool ended=false;
    while(not ended)
      {
	Coords c;
	for(int mu=0;mu<NDIM;mu++)
	  {
	    int cmu;
	    bool emu;
	    
	    std::tie(cmu,emu)=do_on_master(read_int);
	    
	    c[mu]=(cmu+glbSize[mu])%glbSize[mu];
	    
	    ended|=emu;
	  }
	
	if(not ended)
	  {
	    //search where data is stored
	    const auto [wrank,iloc]=
	      getLoclxAndRankOfCoords(c);
	    if(rank==wrank) sl.push_back(std::make_pair(iloc,list_of_filtered.size()*nranks));
	    
	    int iglb=glblxOfCoord(c);
	    list_of_filtered.insert(iglb);
	  }
      }
    
    //close file if opened
    close_file(fin);
    
    fft_filterer.emplace_back(list_of_filtered.size(),sl,fileout_suff);
  }
  
  //perform fft and store the propagators
  void propagators_fft(const int& ihit)
  {
    LxField<spincolor> qtilde("qtilde",WITH_HALO);
    
    int nf=fft_filterer.size();
    std::vector<spincolor*> qfilt(nf);
    std::vector<spincolor*> qfilt_temp(nf);
    for(int i=0;i<nf;i++)
      {
	qfilt[i]=nissa_malloc("qfilt",fft_filterer[i].nfft_filtered*nso_spi*nso_col,spincolor);
	qfilt_temp[i]=nissa_malloc("qfilt_temp",fft_filterer[i].nfft_filtered,spincolor);
      }
    double fft_sign=-1;
    for(size_t iprop=0;iprop<fft_prop_list.size();iprop++)
      {
	CRASH("dependencies are broken");
	const std::string tag=fft_prop_list[iprop];
	MASTER_PRINTF("Fourier transforming propagator %s\n",tag.c_str());
	
	//loop on dirac and color source index
	for(int id_so=0;id_so<nso_spi;id_so++)
	  for(int ic_so=0;ic_so<nso_col;ic_so++)
	    {
	      START_TIMING(fft_time,nfft_tot);
	      
	      //perform fft
	      // LxField<spincolor>& q=Q[tag][so_sp_col_ind(id_so,ic_so)];
	      
	      CRASH("reimplement");
	      //fft4d((complex*)qtilde,(complex*)q,sizeof(spincolor)/sizeof(complex),fft_sign,1);
	      put_fft_source_phase(qtilde,fft_sign);
	      
	      //gather - check the rewriting pattern above!
	      for(int i=0;i<nf;i++)
		{
		  MASTER_PRINTF("Filtering %d/%d\n",i,nf);
		  //fft_filterer[i].fft_filter_remap.communicate(qfilt_temp[i],qtilde,sizeof(spincolor));
		  CRASH("#warning reimplement");
		  // NISSA_PARALLEL_LOOP(imom,0,fft_filterer[i].nfft_filtered)
		  //   spincolor_copy(qfilt[i][imom*nso_spi*nso_col+so_sp_col_ind(id_so,ic_so)],qfilt_temp[i][imom]);
		  // NISSA_PARALLEL_LOOP_END;
		  // set_borders_invalid(qfilt[i]);
		}
	      
	      STOP_TIMING(fft_time);
	    }
	
	//create filename
	for(int i=0;i<nf;i++)
	  {
	    std::string filename=combine("%s/fft_%s",outfolder,tag.c_str());
	    if(fft_filterer[i].file_suffix!="") filename+=combine("_%s",fft_filterer[i].file_suffix.c_str());
	    if(nHits>1) filename+=combine("_hit_%d",ihit);
	    
	    //open and write
	    FILE *fout=open_file(filename,"w");
	    if(rank==0) fwrite(qfilt[i],sizeof(spincolor)*nso_spi*nso_col,fft_filterer[i].nfft_filtered,fout);
	    close_file(fout);
	  }
      }
    
    for(int i=0;i<nf;i++)
      {
	nissa_free(qfilt[i]);
	nissa_free(qfilt_temp[i]);
      }
  }
}
