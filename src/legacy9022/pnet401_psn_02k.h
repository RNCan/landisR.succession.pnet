#ifndef LANDISR_LEGACY9022_PNET401_PSN_02K_HPP
#define LANDISR_LEGACY9022_PNET401_PSN_02K_HPP
// PnET-Succession 4.0.1, controlled single-active-month flux comparison.
// Source: Cohort.cs CalculatePhotosynthesis() 668-895 and
// EcoregionPnETVariables.cs GetSpeciesVariables().
// This uses the C# diagnostic mean fRad and pressure head as FORCINGS.
// It does not yet reproduce canopy ordering, rainfall events or soil water
// updates. Under these constrained conditions fWater and fRad are constant
// or averaged across IMAX, O3=0 and there is no water shortage.
#include "pnet401_monthly.h"
#include "pnet401_core.h"
namespace pnet401_legacy9022 {
struct FirstMayPsn {
 float ftpsn,ftresp_day,dvpd, fwater, fage, ci_modifier, jh2o,
       net_psn,fol_resp,gross_psn,transpiration,net_psn_after_limit;
 bool water_capped;
};
inline FirstMayPsn first_may_psn(float fol, float lai, float frad_mean,
 float presshead, int age, int longevity, float psn_age_red,
 float h3,float h4, float fol_n, float amax_a, float amax_b,
 float dvpd1,float dvpd2,float psnmin,float psnopt,float psnmax,
 float tmin,float tmax,float co2,float q10, int doy, double latitude,
 float water, float rooted_depth_mm, int imax, bool wythers=true) {
 const float values[]={fol,lai,frad_mean,presshead,psn_age_red,h3,h4,fol_n,
   amax_a,amax_b,dvpd1,dvpd2,psnmin,psnopt,psnmax,tmin,tmax,co2,q10,
   water,rooted_depth_mm};
 for(float v:values) finite(v,"Nonfinite 02K parameter");
 if(imax<1 || imax>10000 || age<1 || longevity<1 || psn_age_red<0 ||
    fol<0 || lai<0 || frad_mean<0 || frad_mean>1 || co2<=0 ||
    dvpd1<0 || dvpd2<0 || water<0 || rooted_depth_mm<=0 || q10<=0)
   throw std::invalid_argument("Invalid 02K first-month input");
 Climate climate=climate_factors(doy,latitude,tmin,tmax,
                                  psnmin,psnopt,psnmax,q10,0.0f);
 float fw=fwater(-1.f,-1.f,h3,h4,presshead); // C# spin-up mode
 float agefactor=pnet401_legacy9022::fage(age,longevity,psn_age_red);
 float ci_modifier=fw; // no ozone
 float vpd_modifier=std::max(0.f,1.f-dvpd1*static_cast<float>(
                                  std::pow((double)climate.vpd,(double)dvpd2)));
 // Historical scenario sets CO2AMaxBEff=1, hence AmaxB_CO2=AmaxB.
 float tave=climate.tave;
 float ftemp_resp_day=0.f;
 if(wythers) {
   float base=0.138071f-0.0024519f*tave;
   float tmid=(tave+psnopt)/2.f;
   float base_q10=3.22f-0.046f*tmid;
   ftemp_resp_day=base*q10_factor(base_q10,tave,psnopt);
 } else {
   throw std::invalid_argument("02K only supports Wythers=true; no silent fallback");
 }
 float jh2o=static_cast<float>(0.239*(climate.vpd/(8314.47*(tmin+273.f))));
 if(jh2o<=0.f || fw<=0.f) throw std::invalid_argument("02K wet spring physiology needed");
 // Each C# cohort has IMAX sublayers; outputs are sums over sublayers.
 // The observed mean FRad permits exact aggregation only when other factors
 // do not vary by sublayer and there is no cap on transpiration.
 auto one=carbon_flux_no_ozone(0.f,fol,lai,fw,frad_mean,agefactor,
          climate.ft_psn,ftemp_resp_day,vpd_modifier,amax_a,amax_b,
          fol_n,co2,ci_modifier,tmin,tave,jh2o,
          climate.daylength_seconds,31,imax,water,rooted_depth_mm);
 // If capped, the correct full calculation requires sequential hydrology and
 // individual sublayers. Reject such case instead of reporting fake accuracy.
 bool capped=one.transpiration>=water*rooted_depth_mm-1e-6f;
 if(capped) throw std::invalid_argument("02K cap requires sequential sublayer water driver");
 float layers=(float)imax;
 return {climate.ft_psn,ftemp_resp_day,vpd_modifier,fw,agefactor,
         ci_modifier,jh2o, one.net_psn*layers,one.fol_resp*layers,
         one.gross_psn*layers,one.transpiration*layers,
         one.net_psn*layers,false};
}
}
#endif
