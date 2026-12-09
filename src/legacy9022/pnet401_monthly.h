#ifndef LANDISR_LEGACY9022_PNET401_MONTHLY_HPP
#define LANDISR_LEGACY9022_PNET401_MONTHLY_HPP
// Historical C# v4.0.1 port: Extension-PnET-Succession/src/
// EcoregionPnETVariables.cs lines 120-266, 289-298, 331-352, 394-399;
// Cohort.cs lines 514-518, 668-679, 714, 740-820, 846-917.
// All intermediate quantities retain IEEE-754 float precision, as in the C#.
// This is an independently testable monthly SUBKERNEL, NOT succession.
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <limits>
#include <vector>

namespace pnet401_legacy9022 {
inline void finite(float x, const char* name) {
  if (!std::isfinite(x)) throw std::invalid_argument(name);
}
inline int day_span(int month) {
  static const int days[] = {0,31,28,31,30,31,30,31,31,30,31,30,31};
  if(month < 1 || month > 12) throw std::invalid_argument("Month outside 1:12");
  return days[month];
}
inline float day_hours(int doy, double latitude) {
  if(doy<1 || doy>366 || !std::isfinite(latitude) || latitude < -90.0 || latitude > 90.0)
    throw std::invalid_argument("Invalid day of year or latitude");
  const float pi=static_cast<float>(std::acos(-1.0));
  float latrad=static_cast<float>(latitude) * (2.0f*pi)/360.0f;
  float z=0.39785f*static_cast<float>(std::sin(4.868961f+0.017203f*doy +
             0.033446f*static_cast<float>(std::sin(6.224111f+0.017202f*doy))));
  float decl;
  if(std::abs(z)<0.7f) decl=static_cast<float>(std::atan(z/static_cast<float>(std::sqrt(1.0f-z*z))));
  else decl=pi/2.0f-static_cast<float>(std::atan(static_cast<float>(std::sqrt(1.0f-z*z))/z));
  if(std::abs(latrad)>=pi/2.0f)
    latrad=(latitude<0?-1.0f:1.0f)*(pi/2.0f-0.01f);
  float z2=-static_cast<float>(std::tan(decl))*static_cast<float>(std::tan(latrad));
  float h;
  if(z2>=1.0f) h=0;
  else if(z2<=-1.0f) h=pi;
  else {
    float ta=std::abs(z2), ac;
    if(ta<0.7f) ac=1.570796f-static_cast<float>(std::atan(ta/static_cast<float>(std::sqrt(1.0f-ta*ta))));
    else ac=static_cast<float>(std::atan(static_cast<float>(std::sqrt(1.0f-ta*ta))/ta));
    if(z2<0) h=3.141593f-ac;
    else h=ac;
  }
  return 2*(h*24)/(2*pi);
}
inline float q10_factor(float q10, float temp, float opt) {
  if(q10 <= 0.f) throw std::invalid_argument("Q10 must be positive");
  return static_cast<float>(std::pow(static_cast<double>(q10),
                                    static_cast<double>((temp-opt)/10.f)));
}
inline float vapor_pressure(float a, float b, float c, float t) {
  return a*static_cast<float>(std::exp(static_cast<double>(b*t/(t+c))));
}
inline float vpd(float tday, float tmin) {
  const float a=0.61078f;
  float es = tday < 0.f ? vapor_pressure(a,21.87456f,265.5f,tday) :
                              vapor_pressure(a,17.26939f,237.3f,tday);
  float emean = tmin < 0.f ? vapor_pressure(a,21.87456f,265.5f,tmin) :
                               vapor_pressure(a,17.26939f,237.3f,tmin);
  return es-emean;
}
inline float dtemp_response(float tday, float tmin, float topt, float tmax) {
  if(!(tmin<topt && topt<tmax)) throw std::invalid_argument("Psn temperature thresholds are not ordered");
  if(tday < tmin || tday > tmax) return 0.f;
  if(tday <= topt) {
    float maxest=topt+(topt-tmin);
    return std::max(0.f,((maxest-tday)*(tday-tmin)) /
             static_cast<float>(std::pow(static_cast<double>((maxest-tmin)/2.f),2.0)));
  }
  float minest=topt+(topt-tmax);
  return std::max(0.f,((tmax-tday)*(tday-minest)) /
           static_cast<float>(std::pow(static_cast<double>((tmax-minest)/2.f),2.0)));
}
struct Climate {
  float tave, tday, vpd, daylength_seconds, ft_psn, ft_resp_weighted,
        maint_resp_coefficient, dayhours;
};
inline Climate climate_factors(int doy, double latitude, float tmin, float tmax,
                              float psnmin, float psnopt, float psnmax,
                              float q10, float maintresp) {
  finite(tmin,"Tmin invalid"); finite(tmax,"Tmax invalid");
  if(tmin>tmax || maintresp<0.f || !std::isfinite(maintresp))
    throw std::invalid_argument("Bad climate inputs");
  float tave=0.5f*(tmin+tmax);
  float tday=0.5f*(tmax+tave);
  float hr=day_hours(doy,latitude);
  float dlen=60.f*60.f*hr;
  float nlen=60.f*60.f*(24.f-hr);
  float qday=q10_factor(q10,tday,psnopt), qnight=q10_factor(q10,tmin,psnopt);
  float resp=std::min(1.f,(qday*dlen+qnight*nlen)/(dlen+nlen));
  return {tave,tday,vpd(tday,tmin),dlen,
    dtemp_response(tday,psnmin,psnopt,psnmax), resp, maintresp*resp,hr};
}
struct Dormant {
  float nsc_end, respiration_total, respiration_per_layer;
};
inline Dormant dormant_month(float nsc, float woody_root_biomass, float coeff, int imax) {
  // Cohort.CalculatePhotosynthesis: maintenance respiration is calculated on
  // each sublayer; C# subtracts from NSC successively and caps with NSC.
  finite(nsc,"NSC invalid"); finite(woody_root_biomass,"Biomass invalid");finite(coeff,"Maint coefficient invalid");
  if(nsc<0.f || woody_root_biomass<0.f || coeff<0.f || imax<1 || imax>10000)
    throw std::invalid_argument("Invalid PnET dormant month state");
  float resp_total=0.f, last=0.f;
  for(int layer=0; layer<imax; ++layer) {
    last=(1.f/static_cast<float>(imax))*std::min(nsc,coeff*woody_root_biomass);
    nsc -= last;
    resp_total+=last;
  }
  return {nsc, resp_total, last};
}
struct CanopyLayer {float lai, adjusted_halfsat, frad, par_after;};
inline CanopyLayer canopy_layer(float radiation, float co2, float base_half_sat,
                               float co2_half_sat_eff, float lai, float k) {
  finite(radiation,"PAR invalid"); finite(co2,"CO2 invalid");
  finite(base_half_sat,"HalfSat invalid"); finite(co2_half_sat_eff,"CO2 modifier invalid");
  finite(lai,"LAI invalid"); finite(k,"Extinction invalid");
  float intercept=base_half_sat-350.f*co2_half_sat_eff;
  float halfsat=co2_half_sat_eff*co2+intercept;
  if(radiation<0.f || halfsat<=0.f || lai<0.f || k<0.f) throw std::invalid_argument("Invalid canopy parameters");
  float frad=radiation/(radiation+halfsat);
  float below=radiation*static_cast<float>(std::exp(static_cast<double>(-k*lai)));
  return {lai,halfsat,frad,below};
}
struct CarbonFlux {float ref_net_psn, net_psn, fol_resp, gross_psn, transpiration, nsc_end;};
inline CarbonFlux carbon_flux_no_ozone(float nsc, float foliage, float lai,
                                      float fwater, float frad, float fage,
                                      float ft_psn, float ft_resp_day,
                                      float dvpd, float amaxa, float amaxb_co2,
                                      float adjusted_fol_n, float co2, float ci_modifier,
                                      float tmin, float tave, float jh2o,
                                      float daylength_seconds, int monthdays, int imax,
                                      float water, float active_depth_mm) {
  // Isolated flux formulas from Cohort.CalculatePhotosynthesis (v4.0.1).
  // O3 is deliberately zero. No state is changed outside this function.
  float args[]={nsc,foliage,lai,fwater,frad,fage,ft_psn,ft_resp_day,dvpd,
                amaxa,amaxb_co2,adjusted_fol_n,co2,ci_modifier,tmin,tave,jh2o,
                daylength_seconds,water,active_depth_mm};
  for(float x:args) if(!std::isfinite(x)) throw std::invalid_argument("Nonfinite carbon flux input");
  if(imax<=0 || monthdays<=0 || foliage<0 || lai<0 || water<0 || active_depth_mm<0 ||
     co2<=0 || daylength_seconds<=0 || jh2o<=0)
     throw std::invalid_argument("Invalid carbon flux parameter");
  float cica_ratio=(-0.075f*adjusted_fol_n)+0.875f;
  float mod_ratio=cica_ratio*ci_modifier;
  float ci_elev=co2*mod_ratio;
  float delamax_ci=(ci_elev-40.f)/(ci_elev+2.f*40.f)*
      (350.f+2.f*40.f)/(350.f-40.f);
  delamax_ci=std::max(0.f,delamax_ci);
  float v=static_cast<float>(8314.47 * (tmin+273.f) / 101.3);
  float jco2=static_cast<float>(0.139 * ((co2-ci_elev)/v) * 0.00001);
  float jco2_over_jh2o=jco2/(jh2o*ci_modifier);
  float amax=delamax_ci*(amaxa+amaxb_co2*adjusted_fol_n);
  float refpsn=static_cast<float>(monthdays*(amax*dvpd*daylength_seconds*12.f)/1000000000);
  float ftpsn=ft_psn*refpsn;
  float net_nonozone=(1.f/static_cast<float>(imax))*fwater*frad*fage*ftpsn*foliage;
  float ftemp_ref=ft_resp_day*monthdays*(3600.f*24.f)*12.f/1000000000.f*amax;
  float fol_resp=fwater*ftemp_ref*foliage/static_cast<float>(imax);
  float net=net_nonozone;
  float gross=net+fol_resp;
  float transp=static_cast<float>(0.01227*(gross/jco2_over_jh2o));
  float water_available=water*active_depth_mm;
  if(transp>water_available) {
    transp=water_available;
    gross=(transp/0.01227f)*jco2_over_jh2o;
    net=gross-fol_resp;
  }
  return {refpsn,net,fol_resp,gross,transp,nsc+net};
}
} // namespace pnet401_legacy9022
#endif
