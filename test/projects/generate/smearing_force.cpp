#include "base/init.hpp"
#include "base/close.hpp"
#include "operations/smearing/fsmear.hpp"

#include <cmath>

using namespace nissa;

/// Contract an unprojected derivative using the real trace pairing
static double pairing(const LxField<quad_su3>& derivative,
                      const LxField<quad_su3>& variation)
{
  LxField<double> values("pairing");
  PAR(0,
      locVol,
      CAPTURE(TO_READ(derivative),
              TO_READ(variation),
              TO_WRITE(values)),
      x,
  {
    values[x]=0;
    for(int mu=0;mu<NDIM;mu++)
      {
        for(int i=0;i<NCOL;i++)
          for(int j=0;j<NCOL;j++)
            values[x]+=derivative[x][mu][i][j][RE]*variation[x][mu][j][i][RE]
              -derivative[x][mu][i][j][IM]*variation[x][mu][j][i][IM];
      }
  });
  double result;
  values.reduce(result);
  
  return result;
}

/// Make a left SU(3) perturbation with a globally reproducible tangent field
static void perturb(LxField<quad_su3>& out,
                    const LxField<quad_su3>& in,
                    const LxField<quad_su3>& tangent,
                    const double epsilon)
{
  PAR(0,
      locVol,
      CAPTURE(epsilon,
              TO_READ(in),
              TO_READ(tangent),
              TO_WRITE(out)),
      x,
  {
    for(int mu=0;mu<NDIM;mu++)
      {
        su3 Q,E;
        su3_prod_double(Q,tangent[x][mu],epsilon);
        safe_hermitian_exact_i_exponentiate(E,Q);
        unsafe_su3_prod_su3(out[x][mu],E,in[x][mu]);
      }
  });
}

/// Compare the complete stack derivative against central differences
static void check_stack(const fsmear_pars_t& pars,
                        EoField<quad_su3>& original,
                        const LxField<quad_su3>& in,
                        const LxField<quad_su3>& tangent,
                        const LxField<quad_su3>& incoming)
{
  FsmearStack stack(pars,original);
  LxField<quad_su3> direct("direct");
  LxField<quad_su3> stacked("stacked");
  pars.smear(direct,in);
  paste_eo_parts_into_lx_vector(stacked,stack.final_conf());
  PAR(0,
      locVol,
      CAPTURE(TO_WRITE(direct),
              TO_READ(stacked)),
      x,
  {
    for(int mu=0;mu<NDIM;mu++)
      su3_subt(direct[x][mu],direct[x][mu],stacked[x][mu]);
  });
  if(direct.norm2()>1e-22*glbVol)
    CRASH("Forward smearing differs from the retained stack");
  
  EoField<quad_su3> force("force");
  split_lx_vector_into_eo_parts(force,incoming);
  stack.remap(force);
  LxField<quad_su3> derivative("derivative");
  LxField<quad_su3> variation("variation");
  paste_eo_parts_into_lx_vector(derivative,force);
  PAR(0,
      locVol,
      CAPTURE(TO_READ(in),
              TO_READ(tangent),
              TO_WRITE(variation)),
      x,
  {
    for(int mu=0;mu<NDIM;mu++)
      {
        su3 temp;
        unsafe_su3_prod_su3(temp,tangent[x][mu],in[x][mu]);
        su3_prod_idouble(variation[x][mu],temp,1);
      }
  });
  const double analytic=pairing(derivative,variation);
  double best=1e100;
  for(const double epsilon : {1e-3,1e-4,1e-5,1e-6})
    {
      LxField<quad_su3> plus("plus");
      LxField<quad_su3> minus("minus");
      LxField<quad_su3> out("out");
      perturb(plus,in,tangent,epsilon);
      perturb(minus,in,tangent,-epsilon);
      pars.smear(out,plus);
      const double valuePlus=pairing(incoming,out);
      pars.smear(out,minus);
      const double valueMinus=pairing(incoming,out);
      const double numeric=(valuePlus-valueMinus)/(2*epsilon);
      const double error=std::abs(analytic-numeric)/(1+std::abs(analytic));
      best=std::min(best,error);
      MASTER_PRINTF("DERIVATIVE levels=%d eps=%g analytic=%.15g numeric=%.15g error=%g\n",
                    pars.nlevels(),epsilon,analytic,numeric,error);
    }
  
  if(best>3e-7)
    CRASH("Smearing derivative failed, relative error %g",best);
}

/// Exercise identity, stout and nested HEX force propagation
static void validate()
{
  initGrid(8,4);
  LxField<quad_su3> in("in");
  LxField<quad_su3> tangent("tangent");
  LxField<quad_su3> incoming("incoming");
  PAR(0,
      locVol,
      CAPTURE(TO_WRITE(in),
              TO_WRITE(tangent),
              TO_WRITE(incoming)),
      x,
  {
    const double site=glblxOfLoclx[x]+1;
    for(int mu=0;mu<NDIM;mu++)
      {
        su3 raw,Q;
        for(int i=0;i<NCOL;i++)
          for(int j=0;j<NCOL;j++)
            {
              raw[i][j][RE]=0.2*sin(site*0.17+mu*0.3+i*0.9+j*0.7);
              raw[i][j][IM]=0.2*cos(site*0.11+mu*0.4+i*0.8+j*0.5);
              incoming[x][mu][i][j][RE]=sin(site*0.13+mu+i*0.7+j*0.2);
              incoming[x][mu][i][j][IM]=cos(site*0.19+mu+i*0.3+j*0.6);
            }
        unsafe_su3_traceless_hermitian_part(Q,raw);
        safe_hermitian_exact_i_exponentiate(in[x][mu],Q);
        su3_prod_double(tangent[x][mu],Q,0.7);
      }
  });
  EoField<quad_su3> original("original",WITH_HALO_EDGES);
  split_lx_vector_into_eo_parts(original,in);
  fsmear_pars_t pars;
  check_stack(pars,original,in,tangent,incoming);
  
  for(const int nlevels : {1,2})
    {
      stout_pars_t stout;
      stout.nlevels=nlevels;
      stout.rho=0.1;
      pars.pars=stout;
      check_stack(pars,original,in,tangent,incoming);
      
      hex_pars_t hex;
      hex.nlevels=nlevels;
      hex.alpha1=0.95;
      hex.alpha2=0.76;
      hex.alpha3=0.38;
      pars.pars=hex;
      check_stack(pars,original,in,tangent,incoming);
    }
  MASTER_PRINTF("PASS: smearing stacks and force derivatives\n");
}

int main(int narg,
         char** arg)
{
  initNissa(narg,arg);
  validate();
  closeNissa();
  
  return 0;
}
