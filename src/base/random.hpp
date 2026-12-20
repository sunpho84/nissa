#ifndef _RANDOM_HPP
#define _RANDOM_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <fcntl.h>
#include <unistd.h>

#include <base/field.hpp>
#include <base/fieldRng.hpp>
#include <geometry/geometry_eo.hpp>
#include <geometry/geometry_lx.hpp>
#include <new_types/su3_op.hpp>
#include <routines/mpi_routines.hpp>
#include <threads/threads.hpp>

#ifndef EXTERN_RANDOM
# define EXTERN_RANDOM extern
#endif

namespace nissa
{
  //Random types
  const int nrnd_type=7;
  enum rnd_t{RND_ALL_PLUS_ONE,RND_ALL_MINUS_ONE,RND_UNIF,RND_Z2,RND_Z3,RND_Z4,RND_GAUSS};
  const char rnd_t_str[nrnd_type][20]={"AllPlusOne","AllMinusOne","Unif","Z2","Z3","Z4","Gauss"};
  
  /// Transform a pair of uniform doubles into the requested complex noise
  template <typename C>
  CUDA_HOST_AND_DEVICE void transform_random_complex(C&& out,
                                                     const rnd_t type)
  {
    switch(type)
      {
      case RND_ALL_PLUS_ONE: complex_put_to_real(out,1); break;
      case RND_ALL_MINUS_ONE: complex_put_to_real(out,-1); break;
      case RND_UNIF: out[IM]=0; break;
      case RND_Z2: z2Transform(out); break;
      case RND_Z3: complex_iexp(out,2*M_PI*int(out[RE]*3)/3); break;
      case RND_Z4: z4Transform(out); break;
      case RND_GAUSS: BoxMullerTransform(out,{0.0,0.0},{M_SQRT1_2,M_SQRT1_2}); break;
      }
  }
  
  //Source type
  enum source_t{POINT_SOURCE,UNDILUTED_SOURCE,COLOR_DILUTED_SOURCE,SPIN_DILUTED_SOURCE,SPINCOLOR_DILUTED_SOURCE};
  
  /// Field random-number stream
  EXTERN_RANDOM FieldRngStream field_rng_stream;
  
  /// Fill complex-valued local sites from one immutable global-site-addressed reservation
  /// A fixed-parity field uses the supplied parity; the reservation includes every global site
  template <typename F,
            typename T>
  void fill_random_field(F& field,
                         const FieldRngOf<T>& drawer,
                         const rnd_t type,
                         const int wall=-1,
                         const int dir=0,
                         const int parity=0)
  {
    static_assert(sizeof(T)%sizeof(complex)==0);
    field.reset();
    PAR(0,
        field.nSites(),
        CAPTURE(drawer,type,wall,dir,parity,
                out=field.getWritable()),
        site,
        {
          const int lx=(F::fieldCoverage==FULL_SPACE)?site:loclx_of_loceo[parity][site];
          
          if(wall<0 or glbCoordOfLoclx[lx][dir]==wall)
            {
              T noise;
              auto localDrawer=drawer;
              localDrawer.fillLocSite(noise,lx);
              auto* components=reinterpret_cast<complex*>(&noise);
              for(size_t c=0;c<sizeof(T)/sizeof(complex);c++)
                {
                  transform_random_complex(components[c],type);
                  out(site,2*c)=components[c][RE];
                  out(site,2*c+1)=components[c][IM];
                }
            }
        });
  }
  
  /// Stateful stream for scalar decisions, separate from the field stream
  EXTERN_RANDOM Sitmo::Rng scalar_rng;
  
  /// Whether the scalar stream has been initialized
  EXTERN_RANDOM bool scalar_rng_inited;
  
  rnd_t convert_str_to_rnd_t(const char* str);
  
  /// Initialize scalar and site-addressed streams from the seed
  void start_random_generators(const int seed);
  
  /// Restore both streams and the full-width field position from a Sitmo checkpoint
  void start_random_generators(const std::string& state);
  
  /// Serialize both streams, including their keys, counters and field position
  std::string random_generators_state();
  
  /// Reset scalar and field stream initialization
  void stop_random_generators();
  
  //generate a spindiluted vector according to the passed type
  void generate_colorspindiluted_source(LxField<su3spinspin>& source,
					const rnd_t& rtype,
					const int& twall);
  
  //generate a spindiluted vector according to the passed type
  void generate_spindiluted_source(LxField<colorspinspin>& source,
				   const rnd_t& rtype,
				   const int& twall);
  
  //generate an undiluted vector according to the passed type
  void generate_undiluted_source(LxField<spincolor>& source,
				 const rnd_t& rtype,
				 const int& twall);
  
  //generate a fully undiluted source
  void generate_fully_undiluted_lx_source(LxField<color>& source,
					  const rnd_t& rtype,
					  const int& twall,
					  const int& dir=0);
  
  //eo version
  void generate_fully_undiluted_eo_source(EvenOrOddField<color>& source,
					  const rnd_t& rtype,
					  const int& twall,
					  const int& par,
					  const int& dir=0);
  
  void generate_fully_undiluted_eo_source(EoField<color>& source,
					  const rnd_t& rtype,
					  const int& twall,
					  const int& dir=0);
  
  //same for spincolor
  void generate_fully_undiluted_eo_source(EvenOrOddField<spincolor>& source,
					  const rnd_t& rtype,
					  const int& twall,
					  const int& par,
					  const int& dir=0);
  
  void generate_fully_undiluted_eo_source(EoField<spincolor>& source,
					  const rnd_t& rtype,
					  const int& twall,
					  const int& dir=0);
  
  //generate a delta source
  void generate_delta_source(LxField<su3spinspin>& source,
			     const Coords& x);
  
  void generate_delta_eo_source(EoField<su3>& source,
				const Coords& x);

  /// Generate a uniformly distributed lattice coordinate
  Coords generate_random_coord();
  
  using Su3RndCoeffs=
    double[NCOL*(NCOL-1)/2][3];
  
  /// Put a matrix to random used generated coeffs
  template <typename U>
  CUDA_HOST_AND_DEVICE
  void su3_put_to_rnd(U&& u_ran,
		      const Su3RndCoeffs& rndCoeffs)
  {
    su3_put_to_id(u_ran);
    
    int i=0;
    for(size_t i1=0;i1<NCOL;i1++)
      for(size_t i2=i1+1;i2<NCOL;i2++)
	{
	  //generate u0,u1,u2,u3 random on the four dim. sphere
	  const double u0=rndCoeffs[i][0]*2-1;
	  const double alpha=sqrt(1-u0*u0);
	  const double phi=rndCoeffs[i][1]*2*M_PI;
	  const double costheta=rndCoeffs[i][2]*2-1;
	  const double sintheta=sqrt(1-costheta*costheta);
	  const double u3=alpha*costheta;
	  const double u1=alpha*sintheta*cos(phi);
	  const double u2=alpha*sintheta*sin(phi);
	  
	  //define u_l as unit matrix ...
	  su3 u_l;
	  su3_put_to_id(u_l);
	  
	  //... and then modify the elements in the chosen su(2) subgroup
	  u_l[i1][i1][RE]=u0;
	  u_l[i1][i1][IM]=u3;
	  u_l[i1][i2][RE]=u2;
	  u_l[i1][i2][IM]=u1;
	  u_l[i2][i1][RE]=-u2;
	  u_l[i2][i1][IM]=u1;
	  u_l[i2][i2][RE]=u0;
	  u_l[i2][i2][IM]=-u3;
	  
	  safe_su3_prod_su3(u_ran,u_l,u_ran);
	  
	  i++;
	}
  }
  
#if NCOL == 3
  /// Assemble a traceless Hermitian matrix from eight real Gaussian coefficients
  template <typename T>
  CUDA_HOST_AND_DEVICE void herm_from_gauss_coefficients(T&& H,
                                                        const double (&r)[8])
  {
    const double one_by_sqrt3=0.577350269189626;
    const double two_by_sqrt3=1.15470053837925;
    //real part of diagonal elements
    H[0][0][0]= r[2]+one_by_sqrt3*r[7];
    H[1][1][0]=-r[2]+one_by_sqrt3*r[7];
    H[2][2][0]=     -two_by_sqrt3*r[7];
    
    //put immaginary part of diagonal elements to 0
    H[0][0][1]=H[1][1][1]=H[2][2][1]=0;
    
    //remaining
    H[0][1][0]=H[1][0][0]=r[0];
    H[0][1][1]=-(H[1][0][1]=r[1]);
    H[0][2][0]=H[2][0][0]=r[3];
    H[0][2][1]=-(H[2][0][1]=r[4]);
    H[1][2][0]=H[2][1][0]=r[5];
    H[1][2][1]=-(H[2][1][1]=r[6]);
  }
  
#endif
}

#undef EXTERN_RANDOM

#endif
