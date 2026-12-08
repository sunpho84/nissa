#ifndef _BENCH_HPP
#define _BENCH_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include "new_types/su3.hpp"

namespace nissa
{
  //timings
  inline double tot_time{};
  
  inline double tot_comm_time{};
  inline int ntot_comm{};
  inline double cgm_inv_over_time{};
  inline double cgm_inv_over_time1{};
  inline double cgm_inv_over_time2{};
  inline double cgm_inv_over_time3{};
  inline double cgm_inv_over_time4{};
  inline double cgm_inv_over_time5{};
  inline double cgm_inv_over_time6{};
  inline double cg_inv_over_time{};
  inline int ncgm_inv,ncg_inv{};
  inline double portable_stD_app_time{};
  inline int nportable_stD_app{};
  inline int nstout{};
  inline double stout_time{};
  inline int nhex{};
  inline double hex_time{};
  inline int nstout_remap{};
  inline double stout_remap_time{};
  inline int nhex_remap{};
  inline double hex_remap_time{};
  inline int ngluon_force{};
  inline double gluon_force_time{};
  inline double remap_time{};
  inline int nremap{};
  inline double conf_evolve_time{};
  inline int nconf_evolve{};
  inline double quark_force_over_time{};
  inline int nquark_force_over{};
  inline double unitarize_time{};
  inline int nunitarize{};
  inline int perform_benchmark;
 #define NISSA_DEFAULT_PERFORM_BENCHMARK 0
  
#define UNPAUSE_TIMING(TIME) TIME-=take_time()
#define RESET_TIMING(TIME,COUNTER) do{TIME=0;COUNTER=0;}while(0)
#define START_TIMING(TIME,COUNTER) do{TIME-=take_time();COUNTER++;}while(0)
#define STOP_TIMING(TIME) TIME+=take_time()
  
  void bench_memory_bandwidth(int mem_size);
  void bench_memory_copy(double *out,double *in,int size);
  void benchNetSpeed();
  void benchCovariantShift();
  void benchHaloExchange();
  
  const int flops_per_complex_summ=2;
  const int flops_per_complex_prod=6;
  const int flops_per_su3_prod=(NCOL*NCOL/*entries*/*(NCOL*flops_per_complex_prod+(NCOL-1)*flops_per_complex_summ));
  const int flops_per_su3_summ=(NCOL*NCOL/*entries*/*flops_per_complex_summ);
  const int flops_per_link_gauge_tlSym=((28*(NDIM-1)+2/*sq+rect*/+1/*close*/)*flops_per_su3_prod+(11+1/*TA*/)*flops_per_su3_summ);
  const int flops_per_link_gauge_Wilson=((6*(NDIM-1)+1/*close*/)*flops_per_su3_prod+(2+1/*TA*/)*flops_per_su3_summ);
}

#endif
