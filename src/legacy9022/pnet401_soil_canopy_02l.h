#ifndef LANDISR_LEGACY9022_PNET401_SOIL_CANOPY_02L_HPP
#define LANDISR_LEGACY9022_PNET401_SOIL_CANOPY_02L_HPP
// LANDIS-II Core v7 / PnET-Succession 4.0.1 (tag v4.0.1).
// Literal isolated port of PressureHeadSaxton_Rawls.cs and
// Cohort.CalculatePhotosynthesis() canopy PAR attenuation.
// Not a complete canopy layering/RNG or monthly water budget solver.
#include <cmath>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <vector>
#include "pnet401_monthly.h"
#include "pnet401_core.h"
namespace pnet401_legacy9022 {
struct Soil401 {
  float tensionA,tensionB,porosity,fieldcap,wiltpoint;
};
inline Soil401 soil_properties_401(float sand,float clay,float pct_om,
                                   float dens_factor,float gravel) {
  const float v[]={sand,clay,pct_om,dens_factor,gravel};
  for(float x:v) finite(x,"02L nonfinite Saxton soil parameter");
  if(sand<0.f || sand>1.f || clay<0.f || clay>1.f ||
     sand+clay>1.f || pct_om<0.f || dens_factor<=0.f ||
     gravel<0.f || gravel>1.f)
    throw std::invalid_argument("02L invalid soil texture / factor");
  // C# uses double intermediates, then casts tensionA, tensionB, porosity to float.
  const double s=sand,c=clay,o=pct_om,df=dens_factor;
  const double moisture1500 = -.024*s+.487*c+.006*o+.005*s*o-.013*c*o+.068*s*c+.031;
  const double m1500=moisture1500+.14*moisture1500-.02;
  const double p33=-.251*s+.195*c+.011*o+.006*s*o-.027*c*o+.452*s*c+.299;
  const double m33=p33+(1.283*p33*p33-.374*p33-.015);
  const double ppor=.278*s+.034*c+.022*o-.018*s*o-.027*c*o-.584*s*c+.078;
  const double pporAdj=ppor+(.636*ppor-.107);
  const double sandAdjSat=pporAdj+m33+(-.097*s+.043);
  const double density_om=(1.-sandAdjSat)*2.65;
  const double density_comp=density_om*df;
  const float porosity=static_cast<float>(1.-density_comp/2.65);
  const double porosity_change=(1.-density_comp/2.65)-(1.-density_om/2.65);
  const double moist33=m33+.2*porosity_change;
  if(m1500<=0 || moist33<=0 || porosity<=0 || porosity>1.f)
    throw std::invalid_argument("02L physically invalid Saxton intermediate");
  const float tension_b=static_cast<float>((std::log(1500.)-std::log(33.)) /
                         (std::log(moist33)-std::log(m1500)));
  const float tension_a=static_cast<float>(std::exp(std::log(33.)+
                         static_cast<double>(tension_b)*std::log(moist33)));
  if(!std::isfinite(tension_a)||!std::isfinite(tension_b)||tension_a<=0 || tension_b<=0)
    throw std::invalid_argument("02L invalid Saxton tension parameters");
  const float fc=static_cast<float>(std::pow(33.f/tension_a,1.f/-tension_b));
  const float wp=static_cast<float>(std::pow(1500.f/tension_a,1.f/-tension_b));
  return {tension_a,tension_b,porosity,fc,wp};
}
inline float pressure_head_401(float water, const Soil401& soil) {
  finite(water,"02L nonfinite soil water");
  if(water<0.f) throw std::invalid_argument("02L negative soil water");
  // C# Hydrology.GetPressureHead: table[ (int)Math.Round(water * 100.0) ]
  // with ties rounded to even, and water-content table increments of 0.01.
  const double idx_d=std::nearbyint(static_cast<double>(water)*100.0);
  if(idx_d<0 || idx_d>1000000.) throw std::invalid_argument("02L water index out of range");
  const int index=static_cast<int>(idx_d);
  const double wc=static_cast<double>(index)*.01;
  if(wc > static_cast<double>(soil.porosity)) return 0.f;
  if(index==0) return std::numeric_limits<float>::max();
  const double t=static_cast<double>(soil.tensionA)*
                 std::pow(wc,-static_cast<double>(soil.tensionB));
  if(std::isinf(t) || t*.1019977334 > static_cast<double>(std::numeric_limits<float>::max()))
    return std::numeric_limits<float>::max();
  // C#: float pressureHead=(float)(tension*0.1019977334);
  // pressureHead=(float)Math.Round(pressureHead, 2);
  const float scaled=static_cast<float>(t*.1019977334);
  return static_cast<float>(std::nearbyint(static_cast<double>(scaled)*100.)/100.);
}
struct CanopySequence401 {
  std::vector<float> par_in,par_out,frad,adjusted_halfsat;
  float par_final;
};
inline CanopySequence401 canopy_sequence_401(float par0,float co2,
    const std::vector<float>& lai,const std::vector<float>& extinction,
    const std::vector<float>& halfsat,const std::vector<float>& co2_effect,
    const std::vector<int>& order_zero_based) {
  const size_t n=lai.size();
  if(n==0 || n>2000000 || extinction.size()!=n || halfsat.size()!=n ||
     co2_effect.size()!=n || order_zero_based.size()!=n)
    throw std::invalid_argument("02L inconsistent canopy vector sizes");
  finite(par0,"02L invalid PAR0");finite(co2,"02L invalid CO2");
  if(par0<0.f || co2<=0.f) throw std::invalid_argument("02L invalid PAR0/CO2");
  CanopySequence401 res;
  res.par_in.resize(n);res.par_out.resize(n);res.frad.resize(n);
  res.adjusted_halfsat.resize(n);
  std::vector<unsigned char> used(n,0);
  float radiation=par0;
  for(size_t t=0;t<n;++t) {
    const int j=order_zero_based[t];
    if(j<0 || static_cast<size_t>(j)>=n || used[j])
      throw std::invalid_argument("02L canopy order must be a permutation");
    used[j]=1;
    auto c=canopy_layer(radiation,co2,halfsat[j],co2_effect[j],lai[j],extinction[j]);
    res.par_in[t]=radiation;
    res.par_out[t]=c.par_after;
    res.frad[t]=c.frad;
    res.adjusted_halfsat[t]=c.adjusted_halfsat;
    radiation=c.par_after;
  }
  res.par_final=radiation;
  return res;
}
// Explicit-order precipitation processing of the cohort branch of
// Cohort.CalculatePhotosynthesis(), including fast leakage. One sublayer
// (with n precipitation events) at a time; snowmelt and transpiration are
// deliberately outside this helper. SurfaceWater branch preserves the
// source's historical units exactly and is NOT mass-closure qualified.
struct Rain401 {float water,surface,runoff,leakage,infiltration;};
inline Rain401 cohort_rain_401(float water,float event_mm,int events,
      float root_mm,float frost_free_prop,float porosity,float fieldcap,
      float leakage_frac,float capture_capacity,float surface_water) {
  const float v[]={water,event_mm,root_mm,frost_free_prop,porosity,fieldcap,
                   leakage_frac,capture_capacity,surface_water};
  for(float x:v) finite(x,"02L nonfinite rainfall input");
  if(water<0.f || event_mm<0.f || events<0 || events>1000000 ||
     root_mm<=0.f || frost_free_prop<0.f || frost_free_prop>1.f ||
     porosity<=0.f || porosity>1.f || fieldcap<0.f || fieldcap>porosity ||
     leakage_frac<0.f || capture_capacity<0.f || surface_water<0.f)
    throw std::invalid_argument("02L invalid precipitation inputs");
  const float active=root_mm*frost_free_prop;
  float runoff=0.f,leakage=0.f,infiltration=0.f;
  float precip_in=0.f;
  for(int p=0;p<events;++p) {
    const float capacity=porosity*active;
    const float rr=std::min(event_mm,std::max(water*active+event_mm-capacity,0.f));
    float captured=0.f;
    if(capture_capacity>0.f && rr>0.f) {
      captured=std::max(0.f,std::min(rr,capture_capacity-surface_water));
      surface_water+=captured;
    }
    runoff+=rr-captured;
    precip_in=event_mm-rr;
    infiltration+=precip_in;
    water=add_water(water,precip_in,active);
  }
  if(precip_in>0.f) {
    const float drain=std::max(leakage_frac*(water-fieldcap),0.f)*active;
    leakage+=drain;
    water=add_water(water,-drain,active);
    if(surface_water>0.f) {
      // The original 4.0.1 cohort branch mixes volumetric and mm units here.
      const float surface_input=std::min(surface_water,porosity-water);
      surface_water-=surface_input;
      water=add_water(water,surface_input,active);
    }
  }
  return {water,surface_water,runoff,leakage,infiltration};
}
} // namespace pnet401_legacy9022
#endif
