#ifndef LANDISR_LEGACY9022_PNET401_SPINUP_02X_HPP
#define LANDISR_LEGACY9022_PNET401_SPINUP_02X_HPP
// Lot 02X: continuous Jan-May 1651 spinup, ONE first-year pinustro cohort.
// Numerically ported from PnET-Succession v4.0.1 SiteCohorts.Grow()
// and Cohort.CalculatePhotosynthesis(). Uses the validated 02W initial state
// and Troschuetz MT19937. Actual C# monthly values are NEVER forcings.
// Scope guarded: single cohort, 5 layers, zero O3, one year's first leaf flush,
// no remaining snow at onset, no permafrost, no runoff capture, no annual allocation.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <vector>
#include "pnet401_spinup_02w.h"
#include "pnet401_active.h"
#include "pnet401_psn_02k.h"
namespace pnet401_legacy9022 {
struct SpringInputs401 {
  float co2, frac_fol, fr_active_wood, frac_carbon,
    slwmax, slwdel, halfsat, co2_half_sat_effect, extinction,
    fol_n, amax_a, amax_b, dvpd1, dvpd2, h3, h4,
    psn_age_red, leaf_on_threshold;
  int age, longevity;
};
struct SpringMonth401 {
  float foliage,lai,frad,par_out,soil_water,snow,pet,evaporation,
    transpiration,runoff,leakage,net_psn,gross_psn,fol_resp,maintenance,nsc;
  uint64_t rng_counter;
  std::vector<int> rain_events_by_visit;
  std::vector<float> layer_water,layer_frad,layer_net,layer_transp;
};
struct SpringRun401 {
  WinterRun401 winter;
  SpringMonth401 may;
  std::vector<double> all_uniforms;
  WinterState401 final_state;
};
inline SpringRun401 first_spring_401(
 const std::vector<WinterInput401>& wx,uint32_t seed,uint64_t initial_offset,
 float latitude,float initial_nsc,float woody_biomass,float q10,
 float psn_min,float psn_opt,float psn_max,float maintenance_rate,
 const Soil401& soil,float root_mm,float snow_sublim,float precip_int,
 float prec_loss,float leakage_frac,int prec_events,int imax,const SpringInputs401& sp) {
 if(wx.size()!=5||imax!=5||prec_events!=11||sp.age!=1||sp.longevity<1)
   throw std::invalid_argument("02X requires five months, five layers, 11 rain events, first-year cohort");
 for(int m=0;m<5;++m){
   if(wx[(size_t)m].month!=m+1||!std::isfinite(wx[(size_t)m].tmin)||
      !std::isfinite(wx[(size_t)m].tmax)||!std::isfinite(wx[(size_t)m].prec)||
      !std::isfinite(wx[(size_t)m].par0)||wx[(size_t)m].prec<0||wx[(size_t)m].par0<0)
       throw std::invalid_argument("02X requires ordered finite Jan-May climate");
 }
 for(float v:{sp.co2,sp.frac_fol,sp.fr_active_wood,sp.frac_carbon,
   sp.slwmax,sp.slwdel,sp.halfsat,sp.co2_half_sat_effect,sp.extinction,
   sp.fol_n,sp.amax_a,sp.amax_b,sp.dvpd1,sp.dvpd2,sp.h3,sp.h4,
   sp.psn_age_red,sp.leaf_on_threshold})
    if(!std::isfinite(v))throw std::invalid_argument("02X requires finite physiological parameters");
 if(sp.co2<=0||sp.frac_fol<0||sp.frac_fol>1||sp.fr_active_wood<0||
    sp.frac_carbon<=0||sp.frac_carbon>1||sp.slwmax<=0||sp.slwdel<0||
    sp.halfsat<=0||sp.extinction<0||sp.dvpd1<0||sp.dvpd2<0||
    sp.h4<=sp.h3||wx[4].tmin<=sp.leaf_on_threshold||
    !std::isfinite(leakage_frac)||leakage_frac<0.f||
    initial_offset>1000000000ull)
      throw std::invalid_argument("02X scope violation: active May and valid parameters required");
 std::vector<WinterInput401> winter_wx(wx.begin(),wx.begin()+4);
 auto winter=first_leafless_winter_401(winter_wx,seed,initial_offset,latitude,
     initial_nsc,woody_biomass,q10,psn_min,psn_opt,psn_max,
     maintenance_rate,soil.fieldcap,soil,root_mm,snow_sublim,
     precip_int,prec_loss,prec_events,imax);
 std::mt19937 rng(seed);
 rng.discard(winter.final_rng_counter);
 uint64_t cnt=winter.final_rng_counter;
 std::vector<double> draws=winter.rng_first_months;
 draws.reserve(draws.size()+2*(size_t)prec_events);
 const auto& may=wx[4];
 auto cl=climate_factors(may.doy,latitude,may.tmin,may.tmax,
          psn_min,psn_opt,psn_max,q10,maintenance_rate);
 // At initial foliation this cohort has ZERO foliage entering May,
 // so prior-canopy LAI used by interception is zero, as in C#.
 auto snowr=snow_rain_401(winter.final_state.snow,cl.tave,may.prec,5,
   snow_sublim,precip_int,0.f,prec_loss,prec_events);
 if(snowr.melt!=0.f || snowr.snow_after!=0.f)
   throw std::invalid_argument("02X deliberately excludes snowmelt in active May");
 std::vector<int> events(5,0);
 for(int k=0;k<prec_events;++k){
   const int visit=discrete_401(rng,cnt,1,imax,&draws);
   ++events[(size_t)(visit-1)];
 }
 const float factive=std::exp(static_cast<double>(-sp.fr_active_wood*woody_biomass));
 const float ftresp_base=.138071f-.0024519f*cl.tave;
 const float tmid=(cl.tave+psn_opt)/2.f;
 const float ftresp_day=ftresp_base*q10_factor(3.22f-.046f*tmid,cl.tave,psn_opt);
 const float dvpd=std::max(0.f,1.f-sp.dvpd1*static_cast<float>(
        std::pow(static_cast<double>(cl.vpd),static_cast<double>(sp.dvpd2))));
 const float jh2o=static_cast<float>(.239*(cl.vpd/(8314.47*(may.tmin+273.f))));
 if(jh2o<=0)throw std::invalid_argument("02X needs positive May JH2O");
 const float agefactor=fage(sp.age,sp.longevity,sp.psn_age_red);
 float water=winter.final_state.water;
 float nsc=winter.final_state.nsc;
 float foliage=0.f,par=may.par0;
 float sum_lai=0.f,sum_frad=0.f,sum_maintenance=0.f,sum_net=0.f,
       sum_gross=0.f,sum_folresp=0.f,sum_transp=0.f,sum_leak=0.f,sum_runoff=0.f;
 std::vector<float> layer_water,layer_frad,layer_net,layer_transp;
 layer_water.reserve(5);layer_frad.reserve(5);layer_net.reserve(5);layer_transp.reserve(5);
 for(int layer=0;layer<imax;++layer){
   // Rain events are attributed to visit POSITION, not to the physical cohort
   // index. The single-cohort shuffle does not change this ordered sequence.
   auto rain=cohort_rain_401(water,snowr.event_rain,events[(size_t)layer],
           root_mm,1.f,soil.porosity,soil.fieldcap,leakage_frac,0.f,0.f);
   water=rain.water;
   sum_leak+=rain.leakage;sum_runoff+=rain.runoff;
   if(layer==0){
     auto onset=first_foliage_onset(nsc,woody_biomass,factive,sp.frac_fol,
       sp.frac_carbon,cl.maint_resp_coefficient,may.tmin,sp.leaf_on_threshold,
       sp.slwmax,sp.slwdel,5,imax);
     if(!onset.leaf_on)throw std::runtime_error("02X no foliage onset");
     foliage=onset.foliage;nsc=onset.nsc_after_foliage;
     sum_maintenance+=onset.maintenance_first_layer;
   } else {
     const float m=(1.f/(float)imax)*std::min(nsc,cl.maint_resp_coefficient*woody_biomass);
     nsc-=m;sum_maintenance+=m;
   }
   const auto lais=lai_layers(foliage,sp.slwmax,sp.slwdel,imax);
   const float this_lai=lais[(size_t)layer];
   auto canopy=canopy_layer(par,sp.co2,sp.halfsat,sp.co2_half_sat_effect,
                             this_lai,sp.extinction);
   par=canopy.par_after;
   const float ph=pressure_head_401(water,soil);
   const float fw=fwater(-1.f,-1.f,sp.h3,sp.h4,ph);
   if(fw<=0.f)throw std::invalid_argument("02X requires positive May water response");
   auto flux=carbon_flux_no_ozone(nsc,foliage,this_lai,fw,canopy.frad,
       agefactor,cl.ft_psn,ftresp_day,dvpd,sp.amax_a,sp.amax_b,sp.fol_n,
       sp.co2,fw,may.tmin,cl.tave,jh2o,cl.daylength_seconds,31,imax,
       water,root_mm);
   nsc=flux.nsc_end;
   water=add_water(water,-flux.transpiration,root_mm);
   sum_lai+=this_lai;sum_frad+=canopy.frad/(float)imax;
   sum_net+=flux.net_psn;sum_gross+=flux.gross_psn;
   sum_folresp+=flux.fol_resp;sum_transp+=flux.transpiration;
   layer_water.push_back(water);layer_frad.push_back(canopy.frad);
   layer_net.push_back(flux.net_psn);layer_transp.push_back(flux.transpiration);
 }
 const float pet=potential_evap_401(par,cl.tday);
 auto evap=evaporate_401(water,root_mm,1.f,pet,sum_transp,soil);
 water=evap.water_after;
 SpringMonth401 result={foliage,sum_lai,sum_frad,par,water,snowr.snow_after,
     pet,evap.evaporation,sum_transp,sum_runoff,sum_leak,
     sum_net,sum_gross,sum_folresp,sum_maintenance,nsc,cnt,events,
     layer_water,layer_frad,layer_net,layer_transp};
 return {winter,result,draws,{water,snowr.snow_after,nsc,0.f}};
}
}
#endif
