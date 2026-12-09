#ifndef LANDISR_LEGACY9022_PNET401_SPINUP_02Y_HPP
#define LANDISR_LEGACY9022_PNET401_SPINUP_02Y_HPP
// Lot 02Y: sequential Jan-Sep 1651, one pinustro cohort.
// June-Sep extend the already qualified 02X Jan-May trajectory.
// Source: v4.0.1 Cohort.CalculatePhotosynthesis and SiteCohorts.Grow.
// Constrained: no defoliation, ozone, permafrost, surface runoff capture,
// leaf fall, or annual biomass allocation. DO NOT generalize to multiple cohorts.
#include "pnet401_spinup_02x.h"
namespace pnet401_legacy9022 {
struct SummerRun401 {
 SpringRun401 spring;
 std::vector<SpringMonth401> summer;
 std::vector<float> summer_interception;
 std::vector<double> all_uniforms;
 float final_water, final_snow, final_nsc, final_foliage;
 uint64_t final_rng_counter;
};
inline SummerRun401 first_summer_401(
 const std::vector<WinterInput401>& wx,uint32_t seed,uint64_t offset,
 float latitude,float initial_nsc,float biomass,float q10,
 float psn_min,float psn_opt,float psn_max,float maintenance_rate,
 const Soil401& soil,float root_mm,float snow_sublim,float precip_int,
 float prec_loss,float leakage_frac,int prec_events,int imax,
 const SpringInputs401& sp) {
 if(wx.size()!=9 || imax!=5 || prec_events!=11 || sp.age!=1 || sp.longevity!=400)
    throw std::invalid_argument("02Y requires nine months, IMAX=5, 11 rain events, first-year pinustro");
 for(size_t m=0;m<9;++m){
   if(wx[m].month!=(int)m+1 || wx[m].doy<1 || wx[m].doy>366 ||
      !std::isfinite(wx[m].tmin) || !std::isfinite(wx[m].tmax) ||
      !std::isfinite(wx[m].prec) || !std::isfinite(wx[m].par0) ||
      wx[m].tmin>wx[m].tmax || wx[m].prec<0.f || wx[m].par0<0.f)
     throw std::invalid_argument("02Y requires ordered, finite monthly climate Jan-Sep");
 }
 for(int m=5;m<9;++m){
   if(wx[(size_t)m].tmin<=sp.leaf_on_threshold)
      throw std::invalid_argument("02Y summer requires leaves present, no senescence");
 }
 // 02X calculates all January-May states and all exact RNG calls first.
 std::vector<WinterInput401> prefix(wx.begin(),wx.begin()+5);
 auto spring=first_spring_401(prefix,seed,offset,latitude,initial_nsc,biomass,
    q10,psn_min,psn_opt,psn_max,maintenance_rate,soil,root_mm,
    snow_sublim,precip_int,prec_loss,leakage_frac,prec_events,imax,sp);
 float water=spring.final_state.water;
 float snow=spring.final_state.snow;
 float nsc=spring.final_state.nsc;
 const float fol=spring.may.foliage;
 const float active_fraction=std::exp((double)(-sp.fr_active_wood*biomass));
 const float ideal=sp.frac_fol*active_fraction*biomass;
 if(std::fabs(ideal-fol)>1e-4f)throw std::invalid_argument("02Y requires first flush of ideal foliage");
 std::vector<double> draws=spring.all_uniforms;
 draws.reserve(2*5+9*2*prec_events);
 std::mt19937 rng(seed);
 rng.discard(spring.may.rng_counter);
 uint64_t cursor=spring.may.rng_counter;
 std::vector<SpringMonth401> output;output.reserve(4);
 std::vector<float> interceptions;interceptions.reserve(4);
 const float agefactor=fage(sp.age,sp.longevity,sp.psn_age_red);
 for(int m=5;m<9;++m){
   const auto& x=wx[(size_t)m];
   const auto cl=climate_factors(x.doy,latitude,x.tmin,x.tmax,
       psn_min,psn_opt,psn_max,q10,maintenance_rate);
   const auto snowr=snow_rain_401(snow,cl.tave,x.prec,x.month,
        snow_sublim,precip_int,spring.may.lai,prec_loss,prec_events);
   if(snowr.melt!=0.f || snowr.snow_after!=0.f)
     throw std::invalid_argument("02Y excludes summer snow/melt");
   snow=snowr.snow_after;
   interceptions.push_back(snowr.intercepted);
   std::vector<int> rain_counts(5,0);
   for(int j=0;j<prec_events;++j){
     const int visit=discrete_401(rng,cursor,1,imax,&draws);
     ++rain_counts[(size_t)(visit-1)];
   }
   const float base=.138071f-.0024519f*cl.tave;
   const float tmid=(cl.tave+psn_opt)/2.f;
   const float ftresp_day=base*q10_factor(3.22f-.046f*tmid,cl.tave,psn_opt);
   const float dvpd=std::max(0.f,1.f-sp.dvpd1*(float)std::pow((double)cl.vpd,(double)sp.dvpd2));
   const float jh2o=(float)(.239*(cl.vpd/(8314.47*(x.tmin+273.f))));
   if(jh2o<=0.f)throw std::invalid_argument("02Y requires positive summer JH2O");
   float par=x.par0;
   float sum_lai=0.f,sum_frad=0.f,sum_maint=0.f,sum_net=0.f;
   float sum_gross=0.f,sum_folresp=0.f,sum_transp=0.f,sum_leak=0.f,sum_runoff=0.f;
   std::vector<float> water_layers,frad_layers,net_layers,transp_layers;
   water_layers.reserve(5);frad_layers.reserve(5);
   net_layers.reserve(5);transp_layers.reserve(5);
   const auto lais=lai_layers(fol,sp.slwmax,sp.slwdel,imax);
   for(int layer=0;layer<imax;++layer){
     auto rain=cohort_rain_401(water,snowr.event_rain,rain_counts[(size_t)layer],
          root_mm,1.f,soil.porosity,soil.fieldcap,leakage_frac,0.f,0.f);
     water=rain.water;
     sum_leak+=rain.leakage;sum_runoff+=rain.runoff;
     const float maintenance=(1.f/(float)imax)*std::min(nsc,cl.maint_resp_coefficient*biomass);
     nsc-=maintenance;sum_maint+=maintenance;
     const float this_lai=lais[(size_t)layer];
     auto canopy=canopy_layer(par,sp.co2,sp.halfsat,
                sp.co2_half_sat_effect,this_lai,sp.extinction);
     par=canopy.par_after;
     const float ph=pressure_head_401(water,soil);
     const float fw=fwater(-1.f,-1.f,sp.h3,sp.h4,ph);
     if(fw<=0.f)throw std::invalid_argument("02Y requires positive water response");
     auto flux=carbon_flux_no_ozone(nsc,fol,this_lai,fw,canopy.frad,
       agefactor,cl.ft_psn,ftresp_day,dvpd,sp.amax_a,sp.amax_b,sp.fol_n,
       sp.co2,fw,x.tmin,cl.tave,jh2o,cl.daylength_seconds,
       day_span(x.month),imax,water,root_mm);
     nsc=flux.nsc_end;
     water=add_water(water,-flux.transpiration,root_mm);
     sum_lai+=this_lai;sum_frad+=canopy.frad/(float)imax;
     sum_net+=flux.net_psn;sum_gross+=flux.gross_psn;
     sum_folresp+=flux.fol_resp;sum_transp+=flux.transpiration;
     water_layers.push_back(water);frad_layers.push_back(canopy.frad);
     net_layers.push_back(flux.net_psn);transp_layers.push_back(flux.transpiration);
   }
   const float pet=potential_evap_401(par,cl.tday);
   auto evap=evaporate_401(water,root_mm,1.f,pet,sum_transp,soil);
   water=evap.water_after;
   output.push_back({fol,sum_lai,sum_frad,par,water,snow,pet,evap.evaporation,
        sum_transp,sum_runoff,sum_leak,sum_net,sum_gross,sum_folresp,
        sum_maint,nsc,cursor,rain_counts,water_layers,frad_layers,net_layers,transp_layers});
 }
 return {spring,output,interceptions,draws,water,snow,nsc,fol,cursor};
}
} // namespace pnet401_legacy9022
#endif
