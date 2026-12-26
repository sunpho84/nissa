#ifdef HAVE_CONFIG_H
 #include "config.hpp"
#endif

#include <cstring>
#include <math.h>
#include <optional>

#include "dirac_operators/stD/dirac_operator_stD.hpp"
#include "dirac_operators/tmclovD_eoprec/dirac_operator_tmclovD_eoprec.hpp"
#include "hmc/multipseudo/fermion_factors.hpp"
#include "hmc/multipseudo/multipseudo_rhmc_step.hpp"
#include "hmc/hmc.hpp"
#include "new_types/rat_approx.hpp"
#include "new_types/su3.hpp"
#include "operations/remez/remez_algorithm.hpp"
#include "operations/su3_paths/clover_term.hpp"
#include "routines/mpi_routines.hpp"

namespace nissa
{
  /// Fourth root of 2, used to extend the range of eigenvalues
  const double enl_gen=
    pow(2,0.25);
  
  //Return the maximal eigenvalue of the Dirac operator for the passed quark
  double max_eigenval(const quark_content_t& quark,
		      EoField<quad_su3>& eo_conf,
		      const EoField<quad_u1>& backfield,
		      const int& niters)
  {
    pseudofermion_t in(quark.discretiz);
    pseudofermion_t temp1(quark.discretiz);
    pseudofermion_t temp2(quark.discretiz); //not used for stag...
    pseudofermion_t out(quark.discretiz);
    
    //generate the random field
    in.fill();
    
    //perform initial normalization
    [[maybe_unused]]
    const double init_norm=
      in.normalize();
    VERBOSITY_LV3_MASTER_PRINTF("Init norm: %lg\n",init_norm);
    
    //prepare the ingredients
    if(ferm_discretiz::is_stag(quark.discretiz))
      add_backfield_with_stagphases_to_conf(eo_conf,backfield);
    else
      add_backfield_without_stagphases_to_conf(eo_conf,backfield);
    
    // The clover term and its even inverse are built on the phased links, as in the Schur operator
    std::optional<EoField<clover_term_t>> clover;
    std::optional<EvnField<inv_clover_term_t>> invCl_evn;
    if(ferm_discretiz::include_clover(quark.discretiz))
      {
	clover.emplace("max eigenvalue clover");
	clover_term(*clover,quark.cSW,eo_conf);
	invCl_evn.emplace("max eigenvalue even inverse");
	invert_twisted_clover_term(*invCl_evn,quark.mass,quark.kappa,clover->evenPart);
      }
    
    //apply the vector niter times normalizing at each iter
    int iter=0;
    int is_increasing=1;
    double old_eig_max;
    
    double eig_max=0;
    do
      {
	AnisDopPars noAnis{};
	switch(quark.discretiz)
	  {
	  case ferm_discretiz::ROOT_STAG:
            apply_stD2ee_m2(std::get<pseudofermion_t::Stag>(out.field),
                            eo_conf,
                            std::get<pseudofermion_t::Stag>(temp1.field).castFieldCoverage<ODD_SITES>(),
                            sqr(quark.mass),
                            std::get<pseudofermion_t::Stag>(in.field));
	    break;
	  case ferm_discretiz::ROOT_TM_CLOV:
            tmclovDkern_eoprec_square_eos(std::get<pseudofermion_t::Wilson>(out.field),
                                         std::get<pseudofermion_t::Wilson>(temp1.field),
                                         std::get<pseudofermion_t::Wilson>(temp2.field).castFieldCoverage<EVEN_SITES>(),
                                         eo_conf,
                                         quark.kappa,
                                         noAnis,
                                         clover->oddPart,
                                         *invCl_evn,
                                         quark.mass,
                                         std::get<pseudofermion_t::Wilson>(in.field));
	    break;
	  default:
	    CRASH("not supported yet");
	  }
	
	//compute the norm
	old_eig_max=eig_max;
	eig_max=in.normalize(out);
	
	if((iter++)>0)
	  is_increasing=(eig_max/old_eig_max-1>1e-14);
	VERBOSITY_LV2_MASTER_PRINTF("max_eigen search mass %lg, iter %d, eig %16.16lg\n",quark.mass,iter,eig_max);
      }
    while(iter<niters and is_increasing);
    
    //remove the background field
    if(ferm_discretiz::is_stag(quark.discretiz))
      rem_backfield_with_stagphases_from_conf(eo_conf,backfield);
    else
      rem_backfield_without_stagphases_from_conf(eo_conf,backfield);
    
    //assume a 10% excess
    eig_max*=1.1;
    VERBOSITY_LV2_MASTER_PRINTF("max_eigen mass %lg: %16.16lg\n",quark.mass,eig_max);
    
    return eig_max;
  }
  
  /// Check that a stored approximation of a shifted power or ratio can be reused as it is
  ///
  /// Such functions are not homogeneous, so unlike x^(num/den) they cannot be rescaled: the
  /// shifts and exponent must agree, and the stored interval must cover the spectrum without being too wide
  bool check_shifted_approx_validity(const rat_approx_t& appr,
				     const rat_approx_t& requested,
				     const double eig_min,
				     const double eig_max,
				     const double maxerr)
  {
    const bool sameFunction=
      appr.degree()!=0 and
      appr.ratio==requested.ratio and
      appr.shiftNum==requested.shiftNum and
      appr.shiftDen==requested.shiftDen and
      appr.num==requested.num and
      appr.den==requested.den;
    
    const bool covers=
      appr.minimum<=eig_min and
      appr.maximum>=eig_max and
      appr.maximum/appr.minimum<pow(enl_gen,4)*eig_max/eig_min;
    
    const double toll=2;
    const bool accurate=
      appr.maxerr>=maxerr/toll and
      appr.maxerr<=maxerr*toll;
    
    VERBOSITY_LV2_MASTER_PRINTF(" Stored %s: same function %d, covers [%lg,%lg] %d, accuracy %d\n",
				requested.functionStr().c_str(),sameFunction,eig_min,eig_max,covers,accurate);
    
    return sameFunction and covers and accurate;
  }
  
  //check that an approximation is valid in the interval passed
  bool check_approx_validity(rat_approx_t &appr,double eig_min,double eig_max,double expo,double maxerr)
  {
    //a stored shifted function is not a power of x
    if(not appr.isPlainPower())
      {
	VERBOSITY_LV2_MASTER_PRINTF(" Stored approximation is of %s, not of a power\n",appr.functionStr().c_str());
	return false;
      }
    
    //compute condition numbers
    double cond_numb=eig_max/eig_min;
    
    //check that approximation is valid
    bool valid=true;
    
    //check that has been allocated
    if(valid)
      {
	bool allocated=(appr.degree()!=0);
	if(!allocated) VERBOSITY_LV2_MASTER_PRINTF(" Not allocated\n");
	valid&=allocated;
      }
    else
      return false;
    
    //check that exponent is the same
    if(valid)
      {
	double expo_stored=(double)appr.num/appr.den;
	bool expo_is_the_same=(fabs(expo-expo_stored)<1e-14);
	if(!expo_is_the_same) VERBOSITY_LV2_MASTER_PRINTF(" Approx stored is for x^%lg, required is for x^%lg\n",expo_stored,expo);
	valid&=expo_is_the_same;
      }
    else
      return false;
    
    const double cond_numb_stored=
      appr.maximum/appr.minimum;
    
    //check that it can be fitted
    if(valid)
      {
	bool can_fit=(cond_numb<=cond_numb_stored);
	if(!can_fit) VERBOSITY_LV2_MASTER_PRINTF(" Condition number %lg>=%lg (stored)\n",cond_numb,cond_numb_stored);
	valid&=can_fit;
      }
    else
      return false;
    
    //check that approximation it is not exagerated
    if(valid)
      {
	double exc=pow(enl_gen,4);
	double fact=cond_numb_stored/cond_numb;
	bool does_not_exceed=(fact<exc);
	if(!does_not_exceed) VERBOSITY_LV2_MASTER_PRINTF(" Condition number %lg more than %lg smaller (%lg) than %lg (stored)\n",cond_numb,exc,fact,cond_numb_stored);
	valid&=does_not_exceed;
      }
    else
      return false;
    
    //check that the approximation accuracy is close to the required one
    if(valid)
      {
	double toll=2;
	bool is_not_too_precise=(appr.maxerr>=maxerr/toll);
	bool is_not_too_inaccur=(appr.maxerr<=maxerr*toll);
	bool is_accurate=(is_not_too_precise&&is_not_too_inaccur);
	if(!is_accurate) VERBOSITY_LV2_MASTER_PRINTF(" Accuracy %lg more than %lg larger or smaller (%lg) than  %lg (stored)\n",
						     maxerr,toll,appr.maxerr/maxerr,appr.maxerr);
	valid&=is_accurate;
      }
    else
      return false;
    
    return valid;
  }
  
  //scale the rational expansion
  void set_expansions(std::vector<rat_approx_t>& rat_appr,
		      EoField<quad_su3>& eo_conf,
		      const theory_pars_t& theory_pars,
		      const hmc_evol_pars_t& evol_pars)
  {
    //loop over each determinant factor of each flavour
    const int nflavs=
      theory_pars.nflavs();
    const auto factors=fermion_factors(theory_pars);
    const int nfactors=factors.size();
    
    //list of rat_approx to recreate
    int nto_recreate=0;
    std::vector<int> iappr_to_recreate(nappr_per_quark*nfactors);
    std::vector<double> min_to_recreate(nappr_per_quark*nfactors);
    std::vector<double> max_to_recreate(nappr_per_quark*nfactors);
    std::vector<double> maxerr_to_recreate(nappr_per_quark*nfactors);
    
    //check that we have the appropriate number of factors
    rat_appr.resize(nappr_per_quark*nfactors);
    
    // The largest eigenvalue depends only on the flavour, so it is searched once
    const int max_iter=1000;
    std::vector<double> eigMaxOfFlavour(nflavs,0);
    const auto get_eig_max=
      [&](const int iflav)
      {
	if(eigMaxOfFlavour[iflav]==0)
	  eigMaxOfFlavour[iflav]=max_eigenval(theory_pars.quarks[iflav],eo_conf,theory_pars.backfield[iflav],max_iter);
	
	return eigMaxOfFlavour[iflav];
      };
    
    for(int ifactor=0;ifactor<nfactors;ifactor++)
      {
	const FermionFactor& factor=factors[ifactor];
	const int iflav=factor.flavour;
	const quark_content_t &q=theory_pars.quarks[iflav];
	
	//take the pointer to the rational approximations for current factor
	rat_approx_t *appr=&(rat_appr[nappr_per_quark*ifactor]);
        const bool plainFactor=
          factor.shiftNum==0 and not factor.ratio;
        
        if(q.discretiz==ferm_discretiz::ROOT_TM_CLOV and q.deg==2 and evol_pars.npseudo_fs[iflav]==1 and plainFactor)
          {
            // K_+ provides the heatbath square root directly, without a rational fit
            // Action and force use the exact inverse, represented by one unit-weight zero pole
            for(int i=0;i<nappr_per_quark;i++)
              {
                appr[i]=rat_approx_t{};
                appr[i].num=1;
                appr[i].den=2;
                
                if(i!=RAT_APPR_PF_GEN)
                  {
                    appr[i].den=-1;
                    appr[i].resize(1);
                    appr[i].poles[0]=0;
                    appr[i].weights[0]=1;
                  }
                
                snprintf(appr[i].name,sizeof(appr[i].name),"x^(%d/%d)",appr[i].num,appr[i].den);
              }
            
            VERBOSITY_LV1_MASTER_PRINTF("Exact twisted-clover pair: native heatbath and single-pole solver, no rational fit\n");
          }
        else
          {
            const int deg=q.deg;
            const int npf=evol_pars.npseudo_fs[iflav];
            const int root_val=ferm_discretiz::root_needed(q.discretiz);
            
            //find min eigenvalue
            double eig_min;
            switch(q.discretiz)
              {
              case ferm_discretiz::ROOT_STAG:
                eig_min=pow(q.mass,2);
                break;
              case ferm_discretiz::ROOT_TM_CLOV:
                // The Schur kernel inherits sigma_min(D)>=|mu| from the full operator
                if(q.mass==0)
                  CRASH("Rooted twisted clover requires a nonzero twisted mass");
                
                eig_min=pow(q.mass,2);
                break;
              default: CRASH("unknown");
                eig_min=0;
              }
            
            //generate the three approximations
            int extra_fact[nappr_per_quark]={2*root_val,-root_val,-root_val};
            double maxerr[nappr_per_quark]={sqrt(evol_pars.pf_action_residue),sqrt(evol_pars.pf_action_residue),sqrt(evol_pars.md_residue)};
            for(int i=0;i<nappr_per_quark;i++)
              {
                //compute condition number and exponent
                int num=deg,den=extra_fact[i]*npf;
                double expo=(double)num/den;
                
                //print the name, marking shifted functions
                if(plainFactor)
                  snprintf(appr[i].name,20,"x^(%d/%d)",num,den);
                else
                  snprintf(appr[i].name,20,"%s^(%d/%d)",factor.ratio?"ratio":"shifted",num,den);
                
                rat_approx_t requested;
                requested.num=num;
                requested.den=den;
                requested.shiftNum=factor.shiftNum;
                requested.shiftDen=factor.shiftDen;
                requested.ratio=factor.ratio;
                
                if(plainFactor)
                  {
                    // Rational factors require an actual spectral interval
                    const double eig_max=get_eig_max(iflav);
                    
                    //check if the approx is valid or not and in any case fit exponents
                    VERBOSITY_LV2_MASTER_PRINTF("Checking validity of approx %d/3 for factor %d/%d (%s)\n",i+1,ifactor+1,nfactors,appr[i].name);
                    bool valid=check_approx_validity(appr[i],eig_min,eig_max,expo,maxerr[i]);
                    appr[i].num=num;
                    appr[i].den=den;
                    
                    //if the approximation is valid scale it
                    if(valid)
                      {
                        if(num==-den) VERBOSITY_LV2_MASTER_PRINTF("Exact approximation, not modifying\n");
                        else
                          {
                            VERBOSITY_LV2_MASTER_PRINTF("Stored rational approximation valid, adapting it quickly\n");
                            
                            //center the arithmetic average
                            double scale=sqrt(eig_max*eig_min)/sqrt(appr[i].minimum*appr[i].maximum);
                            double scale_extra=pow(scale,expo);
                            
                            //scale the rational approximation
                            appr[i].minimum*=scale;
                            appr[i].maximum*=scale;
                            appr[i].cons*=scale_extra;
                            for(int iterm=0;iterm<appr[i].degree();iterm++)
                              {
                                appr[i].poles[iterm]*=scale;
                                appr[i].weights[iterm]*=scale*scale_extra;
                              }
                          }
                      }
                    else
                      {
                        VERBOSITY_LV2_MASTER_PRINTF("Stored rational approximation not valid, scheduling to generate a new one\n");
                        iappr_to_recreate[nto_recreate]=i+nappr_per_quark*ifactor;
                        min_to_recreate[nto_recreate]=eig_min/enl_gen;
                        max_to_recreate[nto_recreate]=eig_max*enl_gen;
                        maxerr_to_recreate[nto_recreate]=maxerr[i];
                        nto_recreate++;
                      }
                  }
                else
                  if(num==-den or num==den)
                    {
                      // The inverse or first power of a ratio, and the inverse of a shifted operator, are exact for any spectrum
                      generate_approx_of_maxerr(requested,eig_min,INFINITY,maxerr[i],num,den,appr[i].name);
                      appr[i]=requested;
                    }
                  else
                    {
                      const double eig_max=get_eig_max(iflav);
                      VERBOSITY_LV2_MASTER_PRINTF("Checking validity of approx %d/3 for factor %d/%d (%s)\n",i+1,ifactor+1,nfactors,requested.functionStr().c_str());
                      if(check_shifted_approx_validity(appr[i],requested,eig_min,eig_max,maxerr[i]))
                        VERBOSITY_LV2_MASTER_PRINTF("Stored approximation of the shifted function valid, keeping it\n");
                      else
                        {
                          VERBOSITY_LV2_MASTER_PRINTF("Scheduling the approximation of %s\n",requested.functionStr().c_str());
                          char name[20];
                          memcpy(name,appr[i].name,sizeof(name));
                          appr[i]=requested;
                          memcpy(appr[i].name,name,sizeof(name));
                          iappr_to_recreate[nto_recreate]=i+nappr_per_quark*ifactor;
                          min_to_recreate[nto_recreate]=eig_min/enl_gen;
                          max_to_recreate[nto_recreate]=eig_max*enl_gen;
                          maxerr_to_recreate[nto_recreate]=maxerr[i];
                          nto_recreate++;
                        }
                    }
              }
          }
      }
    
    //find out who recreates what
    std::vector<int> rank_recreating(nto_recreate);
    int nrecreated_per_rank=(nto_recreate+nranks-1)/nranks;
    VERBOSITY_LV1_MASTER_PRINTF("Need to recreate %d expansions, %d ranks available\n",nto_recreate,nranks);
    for(int ito=0;ito<nto_recreate;ito++)
      {
	rank_recreating[ito]=ito/nrecreated_per_rank;
	VERBOSITY_LV2_MASTER_PRINTF(" %d will be recreated by %d\n",ito,rank_recreating[ito]);
      }
    
    //create missing ones
    for(int ito=0;ito<nto_recreate;ito++)
      if(rank_recreating[ito]==rank)
	{
	  VERBOSITY_LV2_MASTER_PRINTF("Rank %d recreating approx %d\n",rank,ito);
	  rat_approx_t *rat=&(rat_appr[iappr_to_recreate[ito]]);
	  generate_approx_of_maxerr(*rat,min_to_recreate[ito],max_to_recreate[ito],maxerr_to_recreate[ito],rat->num,rat->den);
	}
    MPI_Barrier(MPI_COMM_WORLD);
    
    //now collect from other nodes
    for(int ito=0;ito<nto_recreate;ito++)
      {
	rat_approx_t *rat=&(rat_appr[iappr_to_recreate[ito]]);
	broadcast(rat,rank_recreating[ito]);
	VERBOSITY_LV1_MASTER_PRINTF("Approximation %s recreated, now %d terms present\n",rat->functionStr().c_str(),rat->degree());
      }
    
    //wait
    MPI_Barrier(MPI_COMM_WORLD);
  }
}
