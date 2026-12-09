#ifndef LANDISR_LEGACY9022_PNET401_SPINUP_02AA_HPP
#define LANDISR_LEGACY9022_PNET401_SPINUP_02AA_HPP
// Lot 02AA: restricted two-year continuous spinup for one pinustro cohort.
// Historical C# 4.0.1 order (SiteCohorts.Grow and Cohort.CalculatePhotosynthesis).
// The first year is computed by the qualified 02Z engine; year 2 inherits
// water, snow, NSC, foliage, biomass, age, canopy LAI and exact RNG state.
// IMPORTANT: validation scope restricted to one cohort, no O3/permafrost,
// no recruitment, no defoliation, one C# Grow() call (same canopy permutation).
#include "pnet401_spinup_02z.h"
namespace pnet401_legacy9022 {
struct TwoYear401 {
 AutumnRun401 year1;
 std::vector<SpringMonth401> second;
 std::vector<float> second_interception, second_biomass,
   second_wood_turnover, second_allocation, second_leaf_fall;
 std::vector<int> second_age;
 std::vector<double> second_uniforms;
 float final_water, final_snow, final_nsc, final_foliage, final_biomass;
 int final_age;
 uint64_t final_rng_cursor;
};

struct MeltRain401 {
 float water,runoff,leakage;
};
// C# cohort order: add melt first; then all assigned rainfall events; then
// perform fast leakage ONCE if either the last rain infiltrated or melt > 0.
inline MeltRain401 melt_rain_02aa(float water,float melt_per_layer,
      float event_mm,int n_events,const Soil401& soil,float root_mm,
      float leakage_frac) {
 float runoff=0.f;
 float last_rain=0.f;
 if(melt_per_layer>0.f) {
   float melt_runoff=std::min(melt_per_layer,
      std::max(water*root_mm+melt_per_layer-soil.porosity*root_mm,0.f));
   runoff+=melt_runoff;
   water=add_water(water,melt_per_layer-melt_runoff,root_mm);
 }
 for(int p=0;p<n_events;++p){
   float rain_runoff=std::min(event_mm,
       std::max(water*root_mm+event_mm-soil.porosity*root_mm,0.f));
   runoff+=rain_runoff;
   last_rain=event_mm-rain_runoff;
   water=add_water(water,last_rain,root_mm);
 }
 float leak=0.f;
 if(last_rain>0.f||melt_per_layer>0.f){
   leak=std::max(leakage_frac*(water-soil.fieldcap),0.f)*root_mm;
   water=add_water(water,-leak,root_mm);
 }
 return {water,runoff,leak};
}

inline TwoYear401 two_years_401(
 const std::vector<WinterInput401>& wx,uint32_t seed,uint64_t offset,
 float latitude,float initial_nsc,float biomass,float q10,
 float psn_min,float psn_opt,float psn_max,float maintenance_rate,
 const Soil401& soil,float root_mm,float snow_sublim,float precip_int,
 float prec_loss,float leakage_frac,int prec_events,int imax,
 const SpringInputs401& sp,float tofol,float toroot,float towood,
 float dnsc,float frac_below_g){
 if(wx.size()!=24)throw std::invalid_argument("02AA requires 24 consecutive months");
 for(int i=0;i<24;++i){
  auto const& m=wx[(size_t)i];
  if(m.month!=i%12+1||!std::isfinite(m.tmin)||!std::isfinite(m.tmax)||
     !std::isfinite(m.prec)||!std::isfinite(m.par0)||m.tmin>m.tmax||
     m.prec<0.f||m.par0<0.f)throw std::invalid_argument("02AA invalid monthly climate");
 }
 std::vector<WinterInput401> first(wx.begin(),wx.begin()+12);
 auto base=first_annual_401(first,seed,offset,latitude,initial_nsc,
    biomass,q10,psn_min,psn_opt,psn_max,maintenance_rate,soil,
    root_mm,snow_sublim,precip_int,prec_loss,leakage_frac,prec_events,
    imax,sp,tofol,toroot,towood,dnsc,frac_below_g);
 float water=base.final_water,snow=base.final_snow,nsc=base.final_nsc,
       fol=base.final_foliage,woodroot=base.final_biomass,
       prior_lai=base.autumn.back().lai;
 int age=base.final_age;
 uint64_t cursor=base.final_rng_counter;
 std::mt19937 rng(seed);rng.discard(cursor);
 std::vector<SpringMonth401> months;months.reserve(12);
 std::vector<float> interceptions,biomasses,woodturn,allocs,leaf_fall;
 std::vector<int> ages;
 std::vector<double> draws;draws.reserve(24*(size_t)prec_events);
 // Same shuffled canopy order for the entire Grow() segment; this cohort
 // was already constructed and shuffled at the start of the first year.
 for(int mi=12;mi<24;++mi){
   auto const& x=wx[(size_t)mi];
   int calendar_month=x.month;
   auto cl=climate_factors(x.doy,latitude,x.tmin,x.tmax,
       psn_min,psn_opt,psn_max,q10,maintenance_rate);
   auto snowr=snow_rain_401(snow,cl.tave,x.prec,calendar_month,
       snow_sublim,precip_int,prior_lai,prec_loss,prec_events);
   snow=snowr.snow_after;
   std::vector<int> event_counts((size_t)imax,0);
   for(int e=0;e<prec_events;++e){
      int target=discrete_401(rng,cursor,1,imax,&draws);
      ++event_counts[(size_t)target-1];
   }
   float par=x.par0,sum_lai=0.f,sum_frad=0.f,sum_maint=0.f;
   float sum_leak=0.f,sum_runoff=0.f,sum_net=0.f,sum_gross=0.f;
   float sum_folresp=0.f,sum_transp=0.f;
   float leaf_litter=0.f,turnover=0.f,allocation=0.f;
   const bool active=x.tmin>sp.leaf_on_threshold;
   const float base_temp=.138071f-.0024519f*cl.tave;
   const float mid=(cl.tave+psn_opt)/2.f;
   const float ftresp_day=base_temp*q10_factor(3.22f-.046f*mid,cl.tave,psn_opt);
   const float dvpd=std::max(0.f,1.f-sp.dvpd1*(float)std::pow((double)cl.vpd,(double)sp.dvpd2));
   const float jh2o=(float)(.239*(cl.vpd/(8314.47*(x.tmin+273.f))));
   const float agefactor=fage(age,sp.longevity,sp.psn_age_red);
   std::vector<float> layers_water,layers_frad,layers_net,layers_transp;
   for(int layer=0;layer<imax;++layer){
      auto rain=melt_rain_02aa(water,snowr.melt/(float)imax,
           snowr.event_rain,event_counts[(size_t)layer],soil,root_mm,leakage_frac);
      water=rain.water;
      sum_runoff+=rain.runoff;sum_leak+=rain.leakage;
      float maintenance=(1.f/(float)imax)*std::min(nsc,cl.maint_resp_coefficient*woodroot);
      nsc-=maintenance;sum_maint+=maintenance;
      if(calendar_month==12&&layer==imax-1){
        const float active_biom=std::exp((double)(-sp.fr_active_wood*woodroot));
        if(nsc/(active_biom*(woodroot+fol))<=.01f)nsc=0.f;
        const float root=std::nearbyintf(frac_below_g*woodroot);
        const float wood=std::nearbyintf((1.f-frac_below_g)*woodroot);
        turnover=root*toroot+wood*towood;
        woodroot-=turnover;
        const float active_after=std::exp((double)(-sp.fr_active_wood*woodroot));
        allocation=std::max(nsc-dnsc*active_after*woodroot,0.f);
        woodroot+=allocation;nsc-=allocation;++age;
      }
      if(!active&&calendar_month==10&&layer==0){
        const float active_biom=std::exp((double)(-sp.fr_active_wood*woodroot));
        leaf_litter=nsc/(active_biom*(woodroot+fol))<=.01f ? fol:tofol*fol;
        fol-=leaf_litter;
      }
      if(active&&calendar_month==5&&layer==0){
        float active_biom=std::exp((double)(-sp.fr_active_wood*woodroot));
        float ideal=sp.frac_fol*active_biom*woodroot;
        if(ideal>fol){
          float fol_cost=std::max(0.f,std::min(nsc,sp.frac_carbon*(ideal-fol)));
          fol+=fol_cost/sp.frac_carbon;
          nsc-=fol_cost;
        }
      }
      const auto lais=lai_layers(fol,sp.slwmax,sp.slwdel,imax);
      float this_lai=lais[(size_t)layer];
      auto canopy=canopy_layer(par,sp.co2,sp.halfsat,
             sp.co2_half_sat_effect,this_lai,sp.extinction);
      par=canopy.par_after;
      sum_lai+=this_lai;sum_frad+=canopy.frad/(float)imax;
      float net=0.f,transp=0.f;
      if(active){
        const float ph=pressure_head_401(water,soil);
        const float fw=fwater(-1.f,-1.f,sp.h3,sp.h4,ph);
        if(fw>0.f&&jh2o>0.f){
          auto flux=carbon_flux_no_ozone(nsc,fol,this_lai,fw,canopy.frad,
             agefactor,cl.ft_psn,ftresp_day,dvpd,sp.amax_a,sp.amax_b,sp.fol_n,
             sp.co2,fw,x.tmin,cl.tave,jh2o,cl.daylength_seconds,
             day_span(calendar_month),imax,water,root_mm);
          nsc=flux.nsc_end;
          water=add_water(water,-flux.transpiration,root_mm);
          net=flux.net_psn;transp=flux.transpiration;
          sum_net+=flux.net_psn;sum_gross+=flux.gross_psn;
          sum_folresp+=flux.fol_resp;sum_transp+=flux.transpiration;
        }
      }
      layers_water.push_back(water);layers_frad.push_back(canopy.frad);
      layers_net.push_back(net);layers_transp.push_back(transp);
   }
   if(snow>0.f)par=0.f;
   float pet=potential_evap_401(par,cl.tday);
   auto evaporation=evaporate_401(water,root_mm,1.f,pet,sum_transp,soil);
   water=evaporation.water_after;
   prior_lai=sum_lai;
   months.push_back({fol,sum_lai,sum_frad,par,water,snow,pet,evaporation.evaporation,
      sum_transp,sum_runoff,sum_leak,sum_net,sum_gross,sum_folresp,sum_maint,nsc,
      cursor,event_counts,layers_water,layers_frad,layers_net,layers_transp});
   interceptions.push_back(snowr.intercepted);biomasses.push_back(woodroot);
   woodturn.push_back(turnover);allocs.push_back(allocation);
   leaf_fall.push_back(leaf_litter);ages.push_back(age);
 }
 return {base,months,interceptions,biomasses,woodturn,allocs,leaf_fall,
    ages,draws,water,snow,nsc,fol,woodroot,age,cursor};
}
} // namespace pnet401_legacy9022
#endif
