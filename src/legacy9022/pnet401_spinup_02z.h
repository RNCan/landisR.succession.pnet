#ifndef LANDISR_LEGACY9022_PNET401_SPINUP_02Z_HPP
#define LANDISR_LEGACY9022_PNET401_SPINUP_02Z_HPP
// Lot 02Z: one pinustro cohort, Jan-Dec 1651. C# v4.0.1 preserved order:
// rain -> maintenance -> December turnover / allocation / aging -> leaf fall
// -> canopy/PAR -> PET/evaporation. The preceding Jan-Sep is 02Y unchanged.
// Scope: one first-year cohort, no defoliation/ozone/permafrost, no capture,
// no other cohorts, no post-spinup establishment, offsets measured in 02U.
#include "pnet401_spinup_02y.h"
namespace pnet401_legacy9022 {
struct AutumnRun401 {
 SummerRun401 summer;
 std::vector<SpringMonth401> autumn;
 std::vector<float> autumn_interception;
 std::vector<float> autumn_leaf_fall,autumn_wood_turnover,autumn_allocation;
 std::vector<float> autumn_biomass,autumn_age;
 std::vector<double> all_uniforms;
 float final_water,final_snow,final_nsc,final_foliage,final_biomass;
 int final_age;
 uint64_t final_rng_counter;
};
inline AutumnRun401 first_annual_401(
 const std::vector<WinterInput401>& wx,uint32_t seed,uint64_t offset,
 float latitude,float initial_nsc,float biomass,float q10,
 float psn_min,float psn_opt,float psn_max,float maintenance_rate,
 const Soil401& soil,float root_mm,float snow_sublim,float precip_int,
 float prec_loss,float leakage_frac,int prec_events,int imax,
 const SpringInputs401& sp,float tofol,float toroot,float towood,
 float dnsc,float frac_below_g) {
 if(wx.size()!=12||imax!=5||prec_events!=11||sp.age!=1||sp.longevity!=400)
  throw std::invalid_argument("02Z requires 12 months, single first-year cohort, 5 layers, 11 rain events");
 for(int i=0;i<12;++i) {
   const auto& m=wx[(size_t)i];
   if(m.month!=i+1||m.doy<1||m.doy>366||!std::isfinite(m.tmin)||
       !std::isfinite(m.tmax)||!std::isfinite(m.prec)||!std::isfinite(m.par0)||
       m.tmin>m.tmax||m.prec<0||m.par0<0)
     throw std::invalid_argument("02Z requires ordered finite Jan-Dec climate");
 }
 for(float v:{tofol,toroot,towood,dnsc,frac_below_g})
  if(!std::isfinite(v)||v<0.f||v>1.f)
    throw std::invalid_argument("02Z invalid annual carbon/turnover parameter");
 if(wx[9].tmin>sp.leaf_on_threshold || wx[10].tmin>sp.leaf_on_threshold ||
    wx[11].tmin>sp.leaf_on_threshold)
  throw std::invalid_argument("02Z requires cold leaf-off Oct-Dec");
 std::vector<WinterInput401> first9(wx.begin(),wx.begin()+9);
 auto summer=first_summer_401(first9,seed,offset,latitude,initial_nsc,biomass,q10,
    psn_min,psn_opt,psn_max,maintenance_rate,soil,root_mm,snow_sublim,
    precip_int,prec_loss,leakage_frac,prec_events,imax,sp);
 std::mt19937 rng(seed);rng.discard(summer.final_rng_counter);
 uint64_t cursor=summer.final_rng_counter;
 float water=summer.final_water,snow=summer.final_snow,nsc=summer.final_nsc;
 float fol=summer.final_foliage;
 float growing_biomass=biomass;
 int age=sp.age;
 float prior_lai=summer.summer.back().lai;
 std::vector<double> draws=summer.all_uniforms;
 draws.reserve(2*5+12*2*prec_events);
 std::vector<SpringMonth401> output;output.reserve(3);
 std::vector<float> interceptions,litters,turnovers,allocations,biomasses,ages;
 for(int mi=9;mi<12;++mi){
   const auto& x=wx[(size_t)mi];
   const auto cl=climate_factors(x.doy,latitude,x.tmin,x.tmax,
       psn_min,psn_opt,psn_max,q10,maintenance_rate);
   const auto snowr=snow_rain_401(snow,cl.tave,x.prec,x.month,
       snow_sublim,precip_int,prior_lai,prec_loss,prec_events);
   snow=snowr.snow_after;
   interceptions.push_back(snowr.intercepted);
   std::vector<int> events(5,0);
   for(int k=0;k<prec_events;++k){
     int visit=discrete_401(rng,cursor,1,imax,&draws);
     ++events[(size_t)(visit-1)];
   }
   float par=x.par0;
   float sum_lai=0.f,sum_frad=0.f,sum_maint=0.f;
   float sum_leak=0.f,sum_runoff=0.f;
   float leaf_fall=0.f,wood_turnover=0.f,allocation=0.f;
   std::vector<float> layer_water,layer_frad,layer_net,layer_transp;
   for(int layer=0;layer<imax;++layer){
     auto rain=cohort_rain_401(water,snowr.event_rain,events[(size_t)layer],
       root_mm,1.f,soil.porosity,soil.fieldcap,leakage_frac,0.f,snowr.melt/(float)imax);
     water=rain.water;
     sum_leak+=rain.leakage;sum_runoff+=rain.runoff;
     float maintenance=(1.f/(float)imax)*
         std::min(nsc,cl.maint_resp_coefficient*growing_biomass);
     nsc-=maintenance;sum_maint+=maintenance;
     // December operations run on last physical layer AFTER respiration.
     if(mi==11&&layer==imax-1){
       const float active=std::exp((double)(-sp.fr_active_wood*growing_biomass));
       const float nsfrac=nsc/(active*(growing_biomass+fol));
       if(nsfrac<=0.01f)nsc=0.f;
       // C# Math.Round, midpoint-to-even, before multiplying turnover rates.
       const float root=std::nearbyintf(frac_below_g*growing_biomass);
       const float wood=std::nearbyintf((1.f-frac_below_g)*growing_biomass);
       wood_turnover=root*toroot+wood*towood;
       growing_biomass-=wood_turnover;
       const float active_after=std::exp((double)(-sp.fr_active_wood*growing_biomass));
       allocation=std::max(nsc-(dnsc*active_after*growing_biomass),0.f);
       growing_biomass+=allocation;
       nsc-=allocation;
       ++age;
     }
     // October first layer invokes FoliageSenescence() only once.
     if(mi==9 && layer==0){
       const float active=std::exp((double)(-sp.fr_active_wood*growing_biomass));
       leaf_fall=(nsc/(active*(growing_biomass+fol))<=.01f)?fol:tofol*fol;
       fol-=leaf_fall;
     }
     const auto lais=lai_layers(fol,sp.slwmax,sp.slwdel,imax);
     const float this_lai=lais[(size_t)layer];
     const auto canopy=canopy_layer(par,sp.co2,sp.halfsat,
                    sp.co2_half_sat_effect,this_lai,sp.extinction);
     par=canopy.par_after;
     sum_lai+=this_lai;sum_frad+=canopy.frad/(float)imax;
     layer_water.push_back(water);layer_frad.push_back(canopy.frad);
     layer_net.push_back(0.f);layer_transp.push_back(0.f);
   }
   if(snow>0.f)par=0.f;
   const float pet=potential_evap_401(par,cl.tday);
   const auto evap=evaporate_401(water,root_mm,1.f,pet,0.f,soil);
   water=evap.water_after;
   prior_lai=sum_lai;
   litters.push_back(leaf_fall);turnovers.push_back(wood_turnover);
   allocations.push_back(allocation);biomasses.push_back(growing_biomass);
   ages.push_back((float)age);
   output.push_back({fol,sum_lai,sum_frad,par,water,snow,pet,evap.evaporation,
      0.f,sum_runoff,sum_leak,0.f,0.f,0.f,sum_maint,nsc,cursor,events,
      layer_water,layer_frad,layer_net,layer_transp});
 }
 return {summer,output,interceptions,litters,turnovers,allocations,biomasses,ages,
    draws,water,snow,nsc,fol,growing_biomass,age,cursor};
}
} // namespace pnet401_legacy9022
#endif
