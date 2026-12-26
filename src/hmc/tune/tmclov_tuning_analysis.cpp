#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <array>
#include <cmath>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>

#include "hmc/tune/tmclov_tuning_analysis.hpp"
#include "routines/ios.hpp"

namespace nissa
{
  namespace
  {
    /// Number of tuned parameters: kappa, mass and cSW
    constexpr int nPars=3;
    
    /// Value with its derivatives with respect to kappa, mass and cSW
    struct Dual
    {
      /// Value
      double v{0};
      
      /// Derivatives
      std::array<double,nPars> d{};
    };
    
    /// Sum
    Dual operator+(const Dual& a,
		   const Dual& b)
    {
      Dual r{a.v+b.v};
      for(int i=0;i<nPars;i++)
	r.d[i]=a.d[i]+b.d[i];
      
      return r;
    }
    
    /// Difference
    Dual operator-(const Dual& a,
		   const Dual& b)
    {
      Dual r{a.v-b.v};
      for(int i=0;i<nPars;i++)
	r.d[i]=a.d[i]-b.d[i];
      
      return r;
    }
    
    /// Product
    Dual operator*(const Dual& a,
		   const Dual& b)
    {
      Dual r{a.v*b.v};
      for(int i=0;i<nPars;i++)
	r.d[i]=a.d[i]*b.v+a.v*b.d[i];
      
      return r;
    }
    
    /// Ratio
    Dual operator/(const Dual& a,
		   const Dual& b)
    {
      Dual r{a.v/b.v};
      for(int i=0;i<nPars;i++)
	r.d[i]=(a.d[i]-r.v*b.d[i])/b.v;
      
      return r;
    }
    
    /// Product with a constant
    Dual operator*(const double a,
		   const Dual& b)
    {
      Dual r{a*b.v};
      for(int i=0;i<nPars;i++)
	r.d[i]=a*b.d[i];
      
      return r;
    }
    
    /// Apply a function of known derivative
    Dual chain(const Dual& a,
	       const double f,
	       const double df)
    {
      Dual r{f};
      for(int i=0;i<nPars;i++)
	r.d[i]=df*a.d[i];
      
      return r;
    }
    
    /// Exponential
    Dual exp(const Dual& a)
    {
      const double e=std::exp(a.v);
      
      return chain(a,e,e);
    }
    
    /// Hyperbolic cosine
    Dual cosh(const Dual& a)
    {
      return chain(a,std::cosh(a.v),std::sinh(a.v));
    }
    
    /// Hyperbolic sine
    Dual sinh(const Dual& a)
    {
      return chain(a,std::sinh(a.v),std::cosh(a.v));
    }
    
    /// Square root
    Dual sqrt(const Dual& a)
    {
      const double s=std::sqrt(a.v);
      
      return chain(a,s,0.5/s);
    }
    
    /// Logarithm
    Dual log(const Dual& a)
    {
      return chain(a,std::log(a.v),1/a.v);
    }
    
    /// Not a number, with no derivatives
    Dual not_a_number()
    {
      Dual r{NAN};
      r.d.fill(NAN);
      
      return r;
    }
    
    /// Average of the correlators over a set of gauge configurations
    using Means=
      std::array<std::vector<Dual>,nTmclovTuningCorrs>;
    
    /// Average the records selected by the weights, folding in time
    ///
    /// P5P5, S0P5 and P5P5same are even under t->T-t and V0P5 is odd, as follows from the
    /// reflection x->-x. With includeSea, the derivative of each average gets
    /// -<C*dS/dlambda>+<C>*<dS/dlambda>, the dependence of the sea through the fermion action S
    Means average(const std::vector<TmclovTuningRecord>& records,
		  const std::vector<double>& weights,
		  const bool includeSea)
    {
      const int T=records.front().corr.data[0][0].size();
      const std::array<double,nTmclovTuningCorrs> parity{+1,-1,+1,+1};
      
      double norm=0;
      for(const double w : weights)
	norm+=w;
      
      std::array<double,nPars> seaMean{};
      if(includeSea)
	for(size_t irec=0;irec<records.size();irec++)
	  for(int ipar=0;ipar<nPars;ipar++)
	    seaMean[ipar]+=weights[irec]/norm*records[irec].corr.sea[ipar];
      
      Means res;
      for(int icorr=0;icorr<nTmclovTuningCorrs;icorr++)
	{
	  res[icorr].assign(T/2+1,Dual{});
	  for(size_t irec=0;irec<records.size();irec++)
	    for(int t=0;t<=T/2;t++)
	      {
		const auto& c=
		  records[irec].corr.data[icorr];
		const double w=weights[irec]/norm;
		auto fold=[&](const int ideriv)
		{
		  return (c[ideriv][t]+parity[icorr]*c[ideriv][(T-t)%T])/2;
		};
		
		const double value=fold(TUNING_VALUE);
		res[icorr][t].v+=w*value;
		for(int ipar=0;ipar<nPars;ipar++)
		  {
		    res[icorr][t].d[ipar]+=w*fold(1+ipar);
		    
		    if(includeSea)
		      res[icorr][t].d[ipar]-=w*value*(records[irec].corr.sea[ipar]-seaMean[ipar]);
		  }
	      }
	}
      
      return res;
    }
    
    /// Solve cosh(M*(T/2-t))/cosh(M*(T/2-t-1))=ratio, propagating the derivatives by Newton iteration
    ///
    /// Not a number if the ratio does not exceed one, where no solution exists
    Dual effective_mass(const Dual& ratio,
			const int t,
			const int T)
    {
      if(not (ratio.v>1))
	return not_a_number();
      
      const double a=T/2.0-t,b=a-1;
      Dual m=log(ratio);
      for(int iter=0;iter<100;iter++)
	{
	  const Dual f=
	    cosh(a*m)/cosh(b*m)-ratio;
	  const Dual df=
	    (a*sinh(a*m)*cosh(b*m)-b*cosh(a*m)*sinh(b*m))/(cosh(b*m)*cosh(b*m));
	  m=m-f/df;
	}
      
      return m;
    }
    
    /// Compute the estimators of an average, with their derivatives
    std::array<std::vector<Dual>,nTmclovTuningEstimators> estimators(const Means& m,
								     const int T,
								     const double mass)
    {
      const auto& pp=m[TUNING_P5P5];
      const auto& vp=m[TUNING_V0P5];
      const auto& sp=m[TUNING_S0P5];
      const auto& ppSame=m[TUNING_P5P5_SAME];
      
      std::array<std::vector<Dual>,nTmclovTuningEstimators> e;
      for(auto& v : e)
	v.assign(T/2,not_a_number());
      
      Dual mu{mass};
      mu.d[TUNING_D_MASS-1]=1;
      
      for(int t=1;t<T/2;t++)
	{
	  e[ESTIMATOR_M_PCAC][t]=(vp[t+1]-vp[t-1])/(4.0*pp[t]);
	  
	  const Dual mEff=
	    effective_mass(pp[t]/pp[t+1],t,T);
	  e[ESTIMATOR_M_EFF][t]=mEff;
	  const Dual mEffSame=
	    effective_mass(ppSame[t]/ppSame[t+1],t,T);
	  e[ESTIMATOR_M_EFF_SAME][t]=mEffSame;
	  e[ESTIMATOR_M_EFF_S0P5][t]=effective_mass(sp[t]/sp[t+1],t,T);
	  
	  // P5P5(t)=G^2/(2*M)*[exp(-M*t)+exp(-M*(T-t))], and f_pi=2*mu*G/M^2 at maximal twist
	  const Dual g2=
	    2.0*mEff*pp[t]/(exp(-t*mEff)+exp(-(T-t)*mEff));
	  const Dual fPi=
	    2.0*mu*sqrt(g2)/(mEff*mEff);
	  e[ESTIMATOR_F_PI][t]=fPi;
	  e[ESTIMATOR_M_OVER_F][t]=mEff/fPi;
	  
	  e[ESTIMATOR_S0P5_RATIO][t]=sp[t]/ppSame[t];
	  
	  // Same r valence quarks give the Osterwalder-Seiler pion, opposite r the twisted mass one
	  e[ESTIMATOR_OS_TM_SPLITTING][t]=mEffSame*mEffSame-mEff*mEff;
	}
      
      return e;
    }
  }
  
  TmclovTuningEstimators compute_tmclov_tuning_estimators(const std::vector<TmclovTuningRecord>& records,
							   const std::vector<double>& weights,
							   const bool includeSea)
  {
    const int T=records.front().corr.data[0][0].size();
    const auto e=
      estimators(average(records,weights,includeSea),T,records.front().mass);
    
    TmclovTuningEstimators res;
    for(int iest=0;iest<nTmclovTuningEstimators;iest++)
      for(const Dual& x : e[iest])
	{
	  res.value[iest].push_back(x.v);
	  res.derivative[iest].push_back(x.d);
	}
    
    return res;
  }
  
  void write_tmclov_tuning_record(FILE* file,
				  const TmclovTuningRecord& record,
				  const int nhits)
  {
    const int T=record.corr.data[0][0].size();
    
    const auto& sea=
      record.corr.sea;
    master_fprintf(file,"# conf %d kappa %.16lg mass %.16lg cSW %.16lg nhits %d discarded %.3lg sea %+.16le %+.16le %+.16le nseahits %d\n",
		   record.iconf,record.kappa,record.mass,record.cSW,nhits,record.corr.discarded,sea[0],sea[1],sea[2],record.corr.nSeaHits);
    master_fprintf(file,"# t");
    for(int icorr=0;icorr<nTmclovTuningCorrs;icorr++)
      master_fprintf(file," %s d%s/dKappa d%s/dMass d%s/dcSW",
		     tmclovTuningCorrName[icorr],tmclovTuningCorrName[icorr],tmclovTuningCorrName[icorr],tmclovTuningCorrName[icorr]);
    master_fprintf(file,"\n");
    
    for(int t=0;t<T;t++)
      {
	master_fprintf(file,"%d",t);
	for(int icorr=0;icorr<nTmclovTuningCorrs;icorr++)
	  for(int ideriv=0;ideriv<nTmclovTuningDerivs;ideriv++)
	    master_fprintf(file," %+.16le",record.corr.data[icorr][ideriv][t]);
	master_fprintf(file,"\n");
      }
  }
  
  std::vector<TmclovTuningRecord> read_tmclov_tuning_data(const std::string& path)
  {
    std::ifstream file(path);
    if(not file.good())
      CRASH("unable to open the tuning data %s",path.c_str());
    
    // Rows of each trajectory, the last record replacing earlier ones
    std::map<int,TmclovTuningRecord> byConf;
    std::vector<std::vector<double>> rows;
    TmclovTuningRecord current{-1,0,0,0,TmclovTuningCorrelators(0)};
    std::array<double,3> seaRead{};
    int nSeaHitsRead=0;
    
    auto store=[&]()
    {
      if(current.iconf>=0)
	{
	  const int T=rows.size();
	  current.corr=TmclovTuningCorrelators(T);
	  for(int t=0;t<T;t++)
	    for(int icorr=0;icorr<nTmclovTuningCorrs;icorr++)
	      for(int ideriv=0;ideriv<nTmclovTuningDerivs;ideriv++)
		current.corr.data[icorr][ideriv][t]=rows[t][1+icorr*nTmclovTuningDerivs+ideriv];
	  current.corr.sea=seaRead;
	  current.corr.nSeaHits=nSeaHitsRead;
	  byConf.insert_or_assign(current.iconf,current);
	}
      rows.clear();
    };
    
    std::string line;
    while(std::getline(file,line))
      {
	char tag[16];
	if(line.rfind("# conf",0)==0)
	  {
	    store();
	    if(sscanf(line.c_str(),"# %15s %d kappa %lg mass %lg cSW %lg",tag,&current.iconf,&current.kappa,&current.mass,&current.cSW)!=5)
	      CRASH("malformed tuning header: %s",line.c_str());
	    
	    // Derivative of the action, absent if not measured
	    seaRead={};
	    nSeaHitsRead=0;
	    const size_t pos=line.find(" sea ");
	    
	    if(pos!=std::string::npos and
	       sscanf(line.c_str()+pos," sea %lg %lg %lg nseahits %d",&seaRead[0],&seaRead[1],&seaRead[2],&nSeaHitsRead)!=4)
	      CRASH("malformed sea in tuning header: %s",line.c_str());
	  }
	else if(not line.empty() and line[0]!='#')
	  {
	    std::istringstream is(line);
	    std::vector<double> row;
	    double x;
	    while(is>>x)
	      row.push_back(x);
	    
	    if(row.size()!=1+nTmclovTuningCorrs*nTmclovTuningDerivs)
	      CRASH("malformed tuning row: %s",line.c_str());
	    rows.push_back(row);
	  }
      }
    store();
    
    std::vector<TmclovTuningRecord> res;
    for(const auto& [iconf,record] : byConf)
      res.push_back(record);
    
    return res;
  }
  
  bool analyze_tmclov_tuning(FILE* report,
			     const std::vector<TmclovTuningRecord>& records)
  {
    const int n=records.size();
    if(n<2)
      {
	master_fprintf(report,"Only %d gauge configurations, at least 2 are needed\n",n);
	
	return false;
      }
    
    const TmclovTuningRecord& first=
      records.front();
    const int T=first.corr.data[0][0].size();
    
    for(const TmclovTuningRecord& r : records)
      if(r.kappa!=first.kappa or r.mass!=first.mass or r.cSW!=first.cSW or (int)r.corr.data[0][0].size()!=T)
	{
	  master_fprintf(report,"Gauge configuration %d has different parameters or time extent\n",r.iconf);
	  
	  return false;
	}
    
    // The dependence of the sea is added only if measured on all the gauge configurations
    bool seaMeasured=true;
    for(const TmclovTuningRecord& r : records)
      seaMeasured&=(r.corr.nSeaHits>0);
    
    // Central estimate and jackknife samples, with valence derivatives or including the sea
    std::array<TmclovTuningEstimators,2> central;
    std::array<std::vector<TmclovTuningEstimators>,2> jack;
    for(const bool includeSea : {false,true})
      if(not includeSea or seaMeasured)
	{
	  central[includeSea]=compute_tmclov_tuning_estimators(records,std::vector<double>(n,1.0),includeSea);
	  for(int i=0;i<n;i++)
	    {
	      std::vector<double> w(n,1.0);
	      w[i]=0;
	      jack[includeSea].push_back(compute_tmclov_tuning_estimators(records,w,includeSea));
	    }
	}
    
    auto err=[&](const bool includeSea,
		 auto&& get)
    {
      double mean=0,var=0;
      for(const TmclovTuningEstimators& e : jack[includeSea])
	mean+=get(e)/n;
      for(const TmclovTuningEstimators& e : jack[includeSea])
	var+=(get(e)-mean)*(get(e)-mean);
      
      return std::sqrt(var*(n-1)/n);
    };
    
    master_fprintf(report,"Twisted-clover tuning estimators of %d gauge configurations, trajectories %d to %d\n",n,first.iconf,records.back().iconf);
    master_fprintf(report,"Parameters: Kappa %.10lg Mass %.10lg cSW %.10lg\n",first.kappa,first.mass,first.cSW);
    if(not seaMeasured)
      master_fprintf(report,"The dependence of the sea was not measured on all the gauge configurations\n");
    
    for(int iest=0;iest<nTmclovTuningEstimators;iest++)
      {
	master_fprintf(report,"\n# %s\n# t value err",tmclovTuningEstimatorName[iest]);
	for(const bool includeSea : {false,true})
	  if(not includeSea or seaMeasured)
	    for(const char* par : {"Kappa","Mass","cSW"})
	      master_fprintf(report," d/d%s%s err",par,includeSea?"(sea)":"");
	master_fprintf(report,"\n");
	
	for(int t=1;t<T/2;t++)
	  {
	    master_fprintf(report,"%d %+.6le %.2le",t,central[false].value[iest][t],
			   err(false,[iest,t](const TmclovTuningEstimators& e){return e.value[iest][t];}));
	    for(const bool includeSea : {false,true})
	      if(not includeSea or seaMeasured)
		for(int ipar=0;ipar<3;ipar++)
		  master_fprintf(report," %+.6le %.2le",central[includeSea].derivative[iest][t][ipar],
				 err(includeSea,[iest,t,ipar](const TmclovTuningEstimators& e){return e.derivative[iest][t][ipar];}));
	    master_fprintf(report,"\n");
	  }
      }
    
    return true;
  }
}
