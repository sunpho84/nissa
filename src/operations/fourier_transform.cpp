#ifdef HAVE_CONFIG_H
 #include "config.hpp"
#endif

#include <array>
#include <type_traits>

#include "base/debug.hpp"
#include "base/field.hpp"
#include "base/vectors.hpp"
#include "geometry/geometry_lx.hpp"
#include "new_types/complex.hpp"
#include "new_types/spin.hpp"
#include "new_types/su3.hpp"
#include "threads/threads.hpp"

#include "fft.hpp"

namespace nissa
{
  /// Multiply each component by exp(i*sign*p_mu/2) for its Lorentz index mu, and by the conjugate for nu
  ///
  /// NLorentz counts the leading indices that are Lorentz ones: 1 for a vector field, 2 for its propagator
  template <int NLorentz,
	    typename T>
  void multiply_by_half_link_phases(LxField<T>& out,
				    const LxField<T>& in,
				    const WhichDirs& dirs,
				    const Momentum& bc,
				    const int& sign,
				    const bool& include_phases)
  {
    static_assert(NLorentz==(int)std::rank_v<T>-1,"Each index of the field must be a Lorentz one");
    
    PAR(0,
	locVol,
	CAPTURE(dirs,
		bc,
		include_phases,
		sign,
		TO_WRITE(out),
		TO_READ(in)),
	imom,
      {
	complex ph[NDIM];
	for(int mu=0;mu<NDIM;mu++)
	  {
	    const double pmu=dirs[mu]*sign*M_PI*(2*glbCoordOfLoclx[imom][mu]+bc[mu]*include_phases)/glbSize[mu];
	    const double pmuh=pmu*0.5;
	    ph[mu][RE]=cos(pmuh);
	    ph[mu][IM]=sin(pmuh);
	  }
	
	for(int mu=0;mu<NDIM;mu++)
	  {
	    if constexpr(NLorentz==1)
	      {
		safe_complex_prod(out[imom][mu],in[imom][mu],ph[mu]);
	      }
	    else
	      {
		for(int nu=0;nu<NDIM;nu++)
		  {
		    safe_complex_prod(out[imom][mu][nu],in[imom][mu][nu],ph[mu]);
		    safe_complex_conj2_prod(out[imom][mu][nu],out[imom][mu][nu],ph[nu]);
		  }
	      }
	  }
      });
  }
  
  /// Multiply all components by the phase exp(i*sum_mu steps_mu*x_mu)
  template <typename T>
  void multiply_by_fractional_phase(LxField<T>& out,
				    const LxField<T>& in,
				    const Momentum& steps)
  {
    /// Number of array indices, including the real and imaginary one of complex
    constexpr int rank=std::rank_v<T>;
    static_assert(rank==2 or rank==3,"Field must be a vector or matrix of complex");
    
    PAR(0,
	locVol,
	CAPTURE(steps,
		TO_WRITE(out),
		TO_READ(in)),
	ivol,
      {
	double arg=0;
	for(int mu=0;mu<NDIM;mu++)
	  arg+=steps[mu]*glbCoordOfLoclx[ivol][mu];
	
	const complex ph={cos(arg),sin(arg)};
	
	for(int i=0;i<(int)std::extent_v<T,0>;i++)
	  {
	    if constexpr(rank==2)
	      {
		safe_complex_prod(out[ivol][i],in[ivol][i],ph);
	      }
	    else
	      {
		for(int j=0;j<(int)std::extent_v<T,1>;j++)
		  safe_complex_prod(out[ivol][i][j],in[ivol][i][j],ph);
	      }
	  }
      });
  }
  
  /// Steps of the phase compensating the boundary conditions, with sign +1 or -1
  inline Momentum fractional_phase_steps(const WhichDirs& dirs,
					 const Momentum& bc,
					 const int& s)
  {
    Momentum steps;
    for(int mu=0;mu<NDIM;mu++)
      steps[mu]=dirs[mu]*s*bc[mu]*M_PI/glbSize[mu];
    
    return steps;
  }
  
  /// Pass a field from momentum to coordinate space, interpreting the free index as source or sink
  ///
  /// NLorentz counts the indices getting the half-link phase, as in multiply_by_half_link_phases
  template <int NLorentz,
	    typename T>
  void pass_field_from_mom_to_x_space(LxField<T>& out,
				      const LxField<T>& in,
				      const WhichDirs& dirs,
				      const Momentum& bc,
				      const int& source_or_sink,
				      const bool& include_phases)
  {
    // +1 if sink, -1 if source
    constexpr std::array<int,2> sign={-1,+1};
    const int s=sign[source_or_sink]*include_phases;
    
    if constexpr(NLorentz>0)
      multiply_by_half_link_phases<NLorentz>(out,in,dirs,bc,sign[source_or_sink],include_phases);
    else
      if(&out!=&in)
	out=in;
    
    fft4d(out,dirs,sign[source_or_sink],0);
    multiply_by_fractional_phase(out,out,fractional_phase_steps(dirs,bc,s));
  }
  
  /// Pass a field from coordinate to momentum space, inverting pass_field_from_mom_to_x_space
  template <int NLorentz,
	    typename T>
  void pass_field_from_x_to_mom_space(LxField<T>& out,
				      const LxField<T>& in,
				      const WhichDirs& dirs,
				      const Momentum& bc,
				      const int& source_or_sink,
				      const bool& include_phases)
  {
    // -1 if sink, +1 if source
    constexpr std::array<int,2> sign={+1,-1};
    const int s=sign[source_or_sink]*include_phases;
    
    multiply_by_fractional_phase(out,in,fractional_phase_steps(dirs,bc,s));
    fft4d(out,dirs,sign[source_or_sink],1);
    
    if constexpr(NLorentz>0)
      multiply_by_half_link_phases<NLorentz>(out,out,dirs,bc,sign[source_or_sink],include_phases);
  }
  
  // spin1field and spin1prop coincide with spin and spinspin as types, so the kind is explicit
#define INSTANTIATE_PASS(TYPE,NLORENTZ)					\
  void pass_ ## TYPE ## _from_mom_to_x_space(LxField<TYPE>& out,	\
					     const LxField<TYPE>& in,	\
					     const WhichDirs& dirs,	\
					     const Momentum& bc,	\
					     const int& source_or_sink,	\
					     const bool& include_phases) \
  {									\
    pass_field_from_mom_to_x_space<NLORENTZ>(out,in,dirs,bc,source_or_sink,include_phases); \
  }									\
									\
  void pass_ ## TYPE ## _from_x_to_mom_space(LxField<TYPE>& out,	\
					     const LxField<TYPE>& in,	\
					     const WhichDirs& dirs,	\
					     const Momentum& bc,	\
					     const int& source_or_sink,	\
					     const bool& include_phases) \
  {									\
    pass_field_from_x_to_mom_space<NLORENTZ>(out,in,dirs,bc,source_or_sink,include_phases); \
  }
  
  INSTANTIATE_PASS(spinspin,0)
  INSTANTIATE_PASS(spin,0)
  INSTANTIATE_PASS(spincolor,0)
  INSTANTIATE_PASS(spin1field,1)
  INSTANTIATE_PASS(spin1prop,2)
  
#undef INSTANTIATE_PASS
}
