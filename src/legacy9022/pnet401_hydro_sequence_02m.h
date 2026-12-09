#ifndef LANDISR_LEGACY9022_PNET401_HYDRO_SEQUENCE_02M_HPP
#define LANDISR_LEGACY9022_PNET401_HYDRO_SEQUENCE_02M_HPP
// 02M: deterministic subcanopy water/carbon sequence adapted from PnET 4.0.1.
// Sources: Cohort.cs CalculatePhotosynthesis() (melt, rain, leakage,
// transpiration cap and reverse carbon calculation), SiteCohorts.cs Grow().
// Events and processing order are explicit inputs; C# RNG and calendar,
// snow model, canopy layer construction, evaporation, active flux derivation
// are NOT implemented here. Surface-water behavior intentionally follows
// historical code (which mixes two units in a few operations).
#include <vector>
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include "pnet401_core.h"
namespace pnet401_legacy9022 {
struct HydroSubstep401 {
 float event_mm, melt_mm, gross_potential, folresp, jratio;
 int events; bool leaf_on;
};
struct HydroSite401 {
 float water, surface, runoff, leakage, transp;
};
struct HydroResult401 {
 std::vector<float> water_before,water_after,surface_after,runoff_step,
  leakage_step,transp_step,gross_step,net_step,water_available_mm;
 std::vector<unsigned char> capped;
 HydroSite401 last;
};
inline void validate_hydro_site_401(HydroSite401 s, float root_depth,
 float frost_free, float porosity, float fieldcap,float leakagefrac,
 float runoff_capture){
 for(float f:{s.water,s.surface,s.runoff,s.leakage,s.transp,
   root_depth,frost_free,porosity,fieldcap,leakagefrac,runoff_capture})
  if(!std::isfinite(f)) throw std::invalid_argument("02M nonfinite hydrology input");
 if(s.water<0||s.water>porosity+1.e-5f||s.surface<0||s.runoff<0||
  s.leakage<0||s.transp<0||root_depth<=0||frost_free<0||
  frost_free>1||porosity<=0||porosity>1||fieldcap<0||
  fieldcap>porosity||leakagefrac<0||runoff_capture<0)
  throw std::invalid_argument("02M invalid site hydrology");
}
inline HydroResult401 hydro_sequence_401(HydroSite401 s, float root_depth,
 float frost_free, float porosity, float fieldcap, float leakagefrac,
 float runoff_capture,const std::vector<HydroSubstep401>& forcings,
 const std::vector<int>& order){
 validate_hydro_site_401(s,root_depth,frost_free,porosity,fieldcap,leakagefrac,runoff_capture);
 const size_t n=forcings.size();
 if(n==0||n>1000000||order.size()!=n)
  throw std::invalid_argument("02M invalid sublayer dimensions");
 HydroResult401 result;
 result.water_before.resize(n);result.water_after.resize(n);
 result.surface_after.resize(n);result.runoff_step.resize(n);
 result.leakage_step.resize(n);result.transp_step.resize(n);
 result.gross_step.resize(n);result.net_step.resize(n);
 result.water_available_mm.resize(n);result.capped.resize(n);
 std::vector<unsigned char> used(n,0);
 const float active=root_depth*frost_free;
 // SiteCohorts.cs samples event counts outside the per-layer loop.
 for(size_t i=0;i<n;++i){
  int j=order[i];
  if(j<0||static_cast<size_t>(j)>=n||used[j])
    throw std::invalid_argument("02M order must be a sublayer permutation");
  used[j]=1;
  const HydroSubstep401 &x=forcings[j];
  for(float f:{x.event_mm,x.melt_mm,x.gross_potential,x.folresp,x.jratio})
   if(!std::isfinite(f)) throw std::invalid_argument("02M nonfinite sublayer forcing");
  if(x.event_mm<0||x.melt_mm<0||x.events<0||x.events>1000000||
     x.gross_potential<0||x.folresp<0||x.jratio<=0)
    throw std::invalid_argument("02M invalid sublayer forcing");
  float runoff0=s.runoff,leak0=s.leakage;
  result.water_before[i]=s.water;
  auto receive=[&](float mm){
   if(mm<=0.f)return mm;
   float excess=std::min(mm,std::max(s.water*active+mm-porosity*active,0.f));
   float captured=0.f;
   if(runoff_capture>0.f && excess>0.f){
    captured=std::max(0.f,std::min(excess,runoff_capture-s.surface));
    s.surface+=captured;
   }
   s.runoff+=excess-captured;
   s.water=add_water(s.water,mm-excess,active);
   return mm-excess;
  };
  if(x.melt_mm>0.f)receive(x.melt_mm);
  float precip_in=0.f;
  for(int k=0;k<x.events;++k)precip_in=receive(x.event_mm);
  // Historical 4.0.1 leakage only when LAST precipitation event infiltrates
  // or melt > 0, after all precipitation events in the sublayer.
  if(precip_in>0.f || x.melt_mm>0.f){
   float leak=std::max(leakagefrac*(s.water-fieldcap),0.f)*active;
   s.leakage+=leak;
   s.water=add_water(s.water,-leak,active);
   if(s.surface>0.f){
    // IMPORTANT: this is exactly the original C# formula, which passes a
    // volumetric deficit as if it were mm. Do not silently repair it.
    float surface_input=std::min(s.surface,porosity-s.water);
    s.surface-=surface_input;
    s.water=add_water(s.water,surface_input,active);
   }
  }
  const float available=s.water*active;
  float gross=0.f,net=0.f,transp=0.f;
  bool capped=false;
  if(x.leaf_on){
   gross=x.gross_potential;
   transp=static_cast<float>(0.01227*(gross/x.jratio));
   if(transp>available){
    capped=true;transp=available;
    gross=(transp/0.01227f)*x.jratio;
   }
   net=gross-x.folresp;
   s.water=add_water(s.water,-transp,active);
   if(s.surface>0.f){
    float surface_input=std::min(s.surface,porosity-s.water);
    s.surface-=surface_input;
    s.water=add_water(s.water,surface_input,active);
   }
   s.transp+=transp;
  }
  result.water_after[i]=s.water;result.surface_after[i]=s.surface;
  result.runoff_step[i]=s.runoff-runoff0;
  result.leakage_step[i]=s.leakage-leak0;
  result.transp_step[i]=transp;result.gross_step[i]=gross;
  result.net_step[i]=net;result.capped[i]=capped;
  result.water_available_mm[i]=available;
 }
 result.last=s;
 return result;
}
} // namespace pnet401_legacy9022
#endif
