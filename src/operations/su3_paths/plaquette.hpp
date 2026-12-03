#ifndef _PLAQUETTE_HPP
#define _PLAQUETTE_HPP

#include "base/field.hpp"
#include "communicate/borders.hpp"
#include "geometry/geometry_eo.hpp"
#include "linalgs/reduce.hpp"
#include "new_types/su3_op.hpp"

namespace nissa
{
    /*
    
      C------D
    n |      |
    u |      |
      A--mu--B
      
      The square path P_{mu,nu} is defined as U(A,mu)U(B,nu)U^(C,mu)U^(A,nu)=
      =U(A,mu)U(B,nu)(U(A,nu)U^(C,mu))^=U(AB,munu)*U^(AC,numu)
  */
  template <typename Plaq,
	    typename Conf>
  CUDA_HOST_AND_DEVICE INLINE_FUNCTION
  void point_plaquette_lx_conf(Plaq&& loc_plaq,
			       const Conf& conf,
			       const int& A)
  {
    loc_plaq[0]=loc_plaq[1]=0.0;
    
    for(int mu=0;mu<NDIM;mu++)
      {
	const int B=loclxNeighup[A][mu];
	
	for(int nu=mu+1;nu<NDIM;nu++)
	  {
	    const int C=loclxNeighup[A][nu];
	    
	    su3 ABD;
	    unsafe_su3_prod_su3(ABD,conf[A][mu],conf[B][nu]);
	    
	    su3 ACD;
	    unsafe_su3_prod_su3(ACD,conf[A][nu],conf[C][mu]);
	    
	    const int ts=(mu!=0 and nu!=0);
	    loc_plaq[ts]+=real_part_of_trace_su3_prod_su3_dag(ABD,ACD);
	  }
      }
  }
  
  /// Computes the global plaquette, separating timelike and not
  inline void global_plaquette(complex& totplaq,
			       const LxField<quad_su3>& conf)
  {
    LxField<complex> point_plaq("point_plaq");
    
    conf.updateHalo();
    
    //loop over all the lattice
    PAR(0,locVol,
	CAPTURE(TO_WRITE(point_plaq),
		TO_READ(conf)),
	ivol,
	{
	  point_plaquette_lx_conf(point_plaq[ivol],conf,ivol);
	});
    
    //reduce as complex and normalize
    complex temp;
    point_plaq.reduce(temp);
    for(int ts=0;ts<2;ts++)
      totplaq[ts]=temp[ts]/(glbVol*NCOL*NCOL);
  }
  
  /////////////////////////////////////////////////////////////////
  
  template <typename Plaq,
	    typename Conf,
	    typename Par>
  CUDA_HOST_AND_DEVICE INLINE_FUNCTION
  void point_plaquette_eo_conf(Plaq&& loc_plaq,
			       const Conf& conf,
			       const Par par,
			       int A)
  {
    loc_plaq[0]=loc_plaq[1]=0;
    
    for(int mu=0;mu<NDIM;mu++)
      {
	const int B=loceo_neighup[par][A][mu];
	
	for(int nu=mu+1;nu<NDIM;nu++)
	  {
	    const int C=loceo_neighup[par][A][nu];
	    
	    su3 ABD,ACD;
	    unsafe_su3_prod_su3(ABD,conf[par][A][mu],conf[!par][B][nu]);
	    unsafe_su3_prod_su3(ACD,conf[par][A][nu],conf[!par][C][mu]);
	    
	    const int ts=(mu!=0 and nu!=0);
	    loc_plaq[ts]+=real_part_of_trace_su3_prod_su3_dag(ABD,ACD);
	  }
      }
  }
  
  inline void global_plaquette(double* totplaq,
			       const EoField<quad_su3>& conf)
  {
    conf.updateHalo();
    
    LxField<complex> point_plaq("point_plaq");
    
    //loop over all the lattice
    FOR_BOTH_PARITIES(par,
		      {
			PAR(0,locVolh,
			    CAPTURE(par,
				    TO_WRITE(point_plaq),
				    TO_READ(conf)),ieo,
			    {
			      point_plaquette_eo_conf(point_plaq[loclx_of_loceo[par][ieo]],conf,par,ieo);
			    });
		      });
    
    //reduce as complex and normalize
    complex temp;
    point_plaq.reduce(temp);
    
    for(int ts=0;ts<2;ts++)
      totplaq[ts]=temp[ts]/(glbVol*NCOL*NCOL);
  }
  
  /// Average plaquette
  template <typename C>
  double global_plaquette(const C& conf)
  {
    double plaq[2];
    
    global_plaquette(plaq,conf);
    
    return (plaq[0]+plaq[1])/2;
  }

  /// Preserve the lexicographic plaquette interface for existing callers
  inline void global_plaquette_lx_conf(double* out,
                                      const LxField<quad_su3>& conf)
  {
    complex values;
    global_plaquette(values,conf);
    for(int i=0;i<2;i++)
      out[i]=values[i];
  }

  /// Preserve the scalar lexicographic plaquette interface
  inline double global_plaquette_lx_conf(const LxField<quad_su3>& conf)
  {
    return global_plaquette(conf);
  }

  /// Preserve the even/odd plaquette interface for existing callers
  inline void global_plaquette_eo_conf(double* out,
                                      const EoField<quad_su3>& conf)
  {
    global_plaquette(out,conf);
  }

  /// Preserve the scalar even/odd plaquette interface
  inline double global_plaquette_eo_conf(const EoField<quad_su3>& conf)
  {
    return global_plaquette(conf);
  }
}

#endif
