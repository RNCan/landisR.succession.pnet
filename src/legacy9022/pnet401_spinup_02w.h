#ifndef LANDISR_LEGACY9022_PNET401_SPINUP_02W_HPP
#define LANDISR_LEGACY9022_PNET401_SPINUP_02W_HPP
// Lot 02W: First continuous, leafless four-month step of ONE newly born cohort.
// Source: LANDIS-II v7, PnET-Succession 4.0.1 SiteCohorts.Grow() and
// Cohort.CalculatePhotosynthesis(). This is NOT a complete SpinUp / succession.
// RNG 02R conversion, C# GetRandomRange order and 11 rain event assignments.
// The initial RNG counter is a measured 02U marker (not inferred here).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <vector>
#include "pnet401_hydro_sequence_02m.h"
#include "pnet401_snow_pet_02n.h"
#include "pnet401_rng_troschuetz_02r.h"
namespace pnet401_legacy9022 {
struct WinterInput401 {
 int month,doy; float tmin,tmax,prec,par0;
};
struct WinterState401 {
 float water,snow,nsc,surface;
};
struct WinterMonth401 {
 int month; uint64_t rng_count;
 float snow,water,pet,evap,leak,runoff,maint,nsc,par_out;
 int n_rain_events;
};
struct WinterRun401 {
 std::vector<WinterMonth401> months;
 std::vector<int> shuffle;
 std::vector<double> rng_first_months;
 WinterState401 final_state;
 uint64_t final_rng_counter;
};
inline double next_troschuetz_401(std::mt19937& rng,uint64_t& cursor){
 ++cursor;
 return convert_troschuetz_nextdouble_401(rng());
}
inline int discrete_401(std::mt19937& rng,uint64_t& cursor,int lo,int hi,
                        std::vector<double>* draw_log=nullptr){
 if(hi<lo)throw std::invalid_argument("02W invalid RNG bounds");
 double skipped=next_troschuetz_401(rng,cursor); // ignored in C# 4.0.1
 double u=next_troschuetz_401(rng,cursor);
 if(draw_log){ draw_log->push_back(skipped);draw_log->push_back(u); }
 int out=lo+static_cast<int>(std::floor(u*static_cast<double>(hi-lo+1)));
 return std::min(out,hi);
}
// Explicit input environment and initial state; no C# fluxes are used as inputs.
inline WinterRun401 first_leafless_winter_401(
 const std::vector<WinterInput401>& wx,
 uint32_t seed,uint64_t rng_offset,float latitude,float initial_nsc,
 float biomass,float q10,float psnmin,float psnopt,float psnmax,
 float maintenance_rate, float water_initial, const Soil401& soil,
 float root_mm,float snow_sublim,float prec_int_const,float prec_loss_frac,
 int prec_events, int imax) {
 if(wx.size()!=4||imax!=5||prec_events!=11)
  throw std::invalid_argument("02W intentionally restricted to four months, 5 sublayers, 11 precipitation events");
 if(rng_offset>100000000||!std::isfinite(latitude)||latitude< -90||latitude>90||
    initial_nsc<0||biomass<0||root_mm<=0||!std::isfinite(water_initial)||
    water_initial<0||water_initial>soil.porosity)
  throw std::invalid_argument("02W invalid initial environment/state");
 std::mt19937 rng(seed);
 rng.discard(rng_offset);
 uint64_t counter=rng_offset;
 // C# one cohort: one bin of IMAX sublayers; GetRandomRange consumes 5 draws.
 std::vector<double> draw_log;draw_log.reserve(2*imax+2*prec_events*4);
 std::vector<int> shuffle;shuffle.reserve(imax);
 std::vector<int> pool;
 for(int k=0;k<imax;++k)pool.push_back(k);
 while(!pool.empty()){
  int k=discrete_401(rng,counter,0,static_cast<int>(pool.size())-1,&draw_log);
  shuffle.push_back(pool[static_cast<size_t>(k)]);
  pool.erase(pool.begin()+k);
 }
 WinterState401 state{water_initial,0.f,initial_nsc,0.f};
 std::vector<WinterMonth401> out;out.reserve(4);
 for(size_t m=0;m<wx.size();++m){
  const auto& x=wx[m];
  if(x.month!=static_cast<int>(m)+1||x.prec<0||x.par0<0)
   throw std::invalid_argument("02W non-contiguous or invalid winter weather");
  auto clim=climate_factors(x.doy,latitude,x.tmin,x.tmax,
                           psnmin,psnopt,psnmax,q10,maintenance_rate);
  auto snow=snow_rain_401(state.snow,clim.tave,x.prec,x.month,
                  snow_sublim,prec_int_const,0.f,prec_loss_frac,prec_events);
  state.snow=snow.snow_after;
  // PnET selects one rain target per event, regardless of rain magnitude.
  std::vector<int> event_counts(static_cast<size_t>(imax),0);
  for(int k=0;k<prec_events;++k){
   const int layer=discrete_401(rng,counter,1,imax,&draw_log);
   ++event_counts[static_cast<size_t>(layer-1)];
  }
  std::vector<HydroSubstep401> hydro_in(static_cast<size_t>(imax));
  for(int k=0;k<imax;++k){
    // C# order assigns precip events to VISIT position, not source layer.
    hydro_in[static_cast<size_t>(k)]={snow.event_rain,snow.melt/imax,0.f,0.f,1.f,
                              event_counts[static_cast<size_t>(k)],false};
  }
  std::vector<int> visit(static_cast<size_t>(imax));
  for(int k=0;k<imax;++k)visit[static_cast<size_t>(k)]=k;
  // For an initially identical single cohort, the shuffled physical layer
  // identity affects neither water nor carbon in the leafless months.
  auto hydro=hydro_sequence_401({state.water,state.surface,0.f,0.f,0.f},
     root_mm,1.f,soil.porosity,soil.fieldcap,1.f,0.f,hydro_in,visit);
  state.water=hydro.last.water;
  state.surface=hydro.last.surface;
  // Snowpack blocks the reported below-canopy PAR even with zero foliage.
  const float par_out=state.snow>0.f ? 0.f : x.par0;
  const float pet=potential_evap_401(par_out,clim.tday);
  const auto evap=evaporate_401(state.water,root_mm,1.f,pet,0.f,soil);
  state.water=evap.water_after;
  auto carbon=dormant_month(state.nsc,biomass,clim.maint_resp_coefficient,imax);
  state.nsc=carbon.nsc_end;
  out.push_back({x.month,counter,state.snow,state.water,pet,evap.evaporation,
       hydro.last.leakage,hydro.last.runoff,carbon.respiration_total,
       state.nsc,par_out,prec_events});
 }
 return {out,shuffle,draw_log,state,counter};
}
}
#endif
