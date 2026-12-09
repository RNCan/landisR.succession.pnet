#ifndef LANDISR_PNET401_SNOW_PET_02N_V49A_HPP
#define LANDISR_PNET401_SNOW_PET_02N_V49A_HPP
// Faithful isolated C# 4.0.1 mechanisms from SiteCohorts.cs lines 474-483,
// 900-950 and Hydrology.cs Calculate_PotentialEvapotranspiration_umol(),
// CalculateEvaporation(). No stochastic RNG / water evolution assumed.
#include <algorithm>
#include <cmath>
#include <vector>
#include <stdexcept>
#include "pnet401_soil_canopy_02l.h"
namespace pnet401 {
inline int month_days_401(int month) {
 static const int m[12]={31,28,31,30,31,30,31,31,30,31,30,31};
 if(month<1 || month>12)throw std::invalid_argument("02N month outside 1..12");
 return m[month-1]; // C# does not add February 29 in leap years
}
struct SnowRain401 {
 float snow_before, snow_after, snow_fraction, snow_new, snow_added,
       snow_sublimed, melt, rain, intercepted, rain_loss, rain_available,
       event_rain;
};
struct SnowClimate401 {float maxmelt,fraction,new_snow,newpack,sublimed,rain;};
inline SnowClimate401 snow_climate_401(float tave,float prec,int month,float snow_sublim_frac){
 const int days=month_days_401(month);
 const float maxmelt=2.74f*std::max(0.f,tave)*static_cast<float>(days);
 const float fraction=static_cast<float>(std::max(0.,std::min(1.,static_cast<double>((tave-2.f)/-7.f))));
 const float new_snow=fraction*prec;
 const float newpack=new_snow*(1.f-snow_sublim_frac);
 const float sublimed=new_snow-newpack;
 const float rain=prec-new_snow;
 return {maxmelt,fraction,new_snow,newpack,sublimed,rain};
}
inline SnowRain401 snow_rain_401(float snow_before,float tave,float prec,
 int month,float snow_sublim_frac,float prec_int_const,float canopy_lai,
 float prec_loss_frac,int events,const SnowClimate401* prepared=nullptr) {
 for(float v:{snow_before,tave,prec,snow_sublim_frac,prec_int_const,
              canopy_lai,prec_loss_frac})
  if(!std::isfinite(v)) throw std::invalid_argument("02N nonfinite snow-rain input");
 if(snow_before<0.f||prec<0.f||snow_sublim_frac<0.f||snow_sublim_frac>1.f||
  prec_int_const<0.f||canopy_lai<0.f||prec_loss_frac<0.f||prec_loss_frac>1.f||
  events<=0||events>1000000)throw std::invalid_argument("02N invalid snow-rain input");
 const auto c=prepared?*prepared:snow_climate_401(tave,prec,month,snow_sublim_frac);
 const float melt=std::min(snow_before,c.maxmelt);
 const float fraction=c.fraction,new_snow=c.new_snow,newpack=c.newpack,sublimed=c.sublimed;
 const float after=snow_before+newpack-melt;
 const float rain=c.rain;
 const float intercepted=rain*static_cast<float>(1.-std::exp(
       static_cast<double>(-prec_int_const*canopy_lai)));
 const float surface=rain-intercepted;
 const float loss=surface*prec_loss_frac;
 const float available=surface-loss;
 if(after<0.f||available<0.f||newpack>prec+1.e-4f)
  throw std::runtime_error("02N invalid computed snow balance");
 return {snow_before,after,fraction,new_snow,newpack,sublimed,
         melt,rain,intercepted,loss,available,available/static_cast<float>(events)};
}
// 02AC v49a: state seeded exactly once at the end of January.
struct SnowChain401 {
 float state;
 int last_month;
 explicit SnowChain401(float january_end):state(january_end),last_month(1) {
  if(!std::isfinite(state)||state<0.f) throw std::invalid_argument("Invalid January snowpack seed");
 }
 SnowRain401 step(float tave,float prec,int month,float sublim,float pint,float lai,float loss,int events){
  if(month!=last_month+1 || month>12) throw std::invalid_argument("Invalid snow chain month");
  auto out=snow_rain_401(state,tave,prec,month,sublim,pint,lai,loss,events);
  state=out.snow_after; last_month=month; return out;
 }
};
// Stewart & Rouse 1976 PET pathway selected in the 4.0.1 Hydrology.cs.
// Note: historical constant energy term produces nonzero PET at zero PAR.
inline float pet_slope_401(double tday){
 const float es=0.6108f*static_cast<float>(std::pow(10.,(7.5*tday)/(237.3+tday)));
 return (4098.f*es)/static_cast<float>(std::pow(tday+237.3,2.));
}
inline float potential_evap_401(double subcanopy_par,double tday,const float* cached_slope=nullptr) {
 if(!std::isfinite(subcanopy_par)||!std::isfinite(tday)||subcanopy_par<0.)
  throw std::invalid_argument("02N invalid PAR/Tday");
 const float rs_w=static_cast<float>(subcanopy_par/1.919);
 const float rs=rs_w*0.0864f;
 const float gamma=0.062f;
 const float slope=cached_slope?*cached_slope:pet_slope_401(tday);
 const float petmj=(slope/(slope+gamma))*(1.624f+0.09265f*rs);
 const float pet=petmj*0.408f;
 const float monthly=pet*30.f; // Fixed 30 days in 4.0.1
 if(!std::isfinite(monthly)||monthly<0.f)throw std::runtime_error("02N invalid PET");
 return monthly;
}
struct Evap401 {float water_before,pet,delivery,aet,evaporation,water_after,pressure_head,critical_ph;};
inline Evap401 evaporate_401(float water,float root_mm,float frost_free,
     float pet,float transpiration,const Soil401& soil) {
 for(float v:{water,root_mm,frost_free,pet,transpiration})
  if(!std::isfinite(v))throw std::invalid_argument("02N nonfinite evap input");
 if(water<0.f||root_mm<=0.f||frost_free<0.f||frost_free>1.f||
   pet<0.f||transpiration<0.f)throw std::invalid_argument("02N invalid evap input");
 const float ph=pressure_head_401(water,soil);
 const float critical=pressure_head_401(soil.fieldcap*0.75f,soil);
 const float delivery=fwater(-1.f,-1.f,critical,153.f,ph);
 const float available=water*root_mm*frost_free;
 const float aet=std::min(delivery*pet,available);
 const float evap=std::max(0.f,std::min((water-soil.wiltpoint)*root_mm*frost_free,
                 std::max(0.f,aet-transpiration)));
 const float newwater=add_water(water,-evap,root_mm*frost_free);
 return {water,pet,delivery,aet,evap,newwater,ph,critical};
}
// C# chooses exactly Ecoregion.PrecipEvents independent draws in the inclusive
// range [1,nlayers]. The RNG engine is intentionally external pending audit.
inline std::vector<int> event_counts_401(int nlayers,const std::vector<int>& draws) {
 if(nlayers<1||nlayers>1000000||draws.size()>1000000)
  throw std::invalid_argument("02N invalid number of rain layers/events");
 std::vector<int> out(static_cast<size_t>(nlayers),0);
 for(int layer:draws){
  if(layer<1||layer>nlayers)throw std::invalid_argument("02N rain event index outside layers");
  ++out[static_cast<size_t>(layer-1)];
 }
 return out;
}
// Replicate GetRandomRange for one bin with externally supplied RNG indices.
// Bounds change after every removal. The caller controls the bin order.
inline std::vector<int> shuffle_bin_401(std::vector<int> bin,
                                        const std::vector<int>& indices) {
 if(bin.size()!=indices.size())throw std::invalid_argument("02N one draw per bin element required");
 std::vector<int> out;out.reserve(bin.size());
 for(int k:indices){
  if(k<0||static_cast<size_t>(k)>=bin.size())
   throw std::invalid_argument("02N invalid draw in shrinking bin");
  out.push_back(bin[static_cast<size_t>(k)]);
  bin.erase(bin.begin()+k);
 }
 return out;
}
} // pnet401
#endif
