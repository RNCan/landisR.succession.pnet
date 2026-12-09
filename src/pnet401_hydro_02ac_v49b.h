#ifndef PNET401_HYDRO_02AC_V49B_H
#define PNET401_HYDRO_02AC_V49B_H
#include "pnet401_snow_pet_02n_v49a.h"
namespace pnet401 {
struct Hydro49b {float water,surface,runoff,leakage;};
inline void refill49b(Hydro49b& s,float porosity,float root,float frost,bool monthly) {
 if(s.surface>0.f && (!monthly || s.water<porosity)) {
  float capacity=monthly? (porosity-s.water)*root*frost : porosity-s.water;
  float input=std::min(s.surface,capacity);
  s.surface-=input; s.water=add_water(s.water,input,root*frost);
 }
}
inline float incoming49b(Hydro49b& s,float incoming,float root,float frost,float porosity,float capture){
 float capacity=porosity*root*frost;
 float excess=std::min(incoming,std::max(s.water*root*frost+incoming-capacity,0.f));
 float captured=0.f;
 if(capture>0.f && excess>0.f){captured=std::max(0.f,std::min(excess,capture-s.surface));s.surface+=captured;}
 s.runoff+=excess-captured;
 float infiltrated=incoming-excess;
 s.water=add_water(s.water,infiltrated,root*frost);
 return infiltrated;
}
inline Hydro49b visit49b(Hydro49b s,float melt,float rain,int count,float root,float frost,float porosity,float fieldcap,float leak,float capture,float transp,bool applied){
 if(melt>0.f) incoming49b(s,melt,root,frost,porosity,capture);
 float precipIn=0.f;
 for(int p=0;p<count;++p) precipIn=incoming49b(s,rain,root,frost,porosity,capture);
 if(precipIn>0.f || melt>0.f){
  float drainage=std::max(leak*(s.water-fieldcap),0.f)*root*frost;
  s.leakage+=drainage;s.water=add_water(s.water,-drainage,root*frost);
  refill49b(s,porosity,root,frost,false);
 }
 if(applied){s.water=add_water(s.water,-transp,root*frost);refill49b(s,porosity,root,frost,false);}
 return s;
}
// SiteCohorts.Grow: dedicated no-cohort branch (v83).
inline Hydro49b bare49b(Hydro49b s,float melt,float rain,float root,float frost,float porosity,float fieldcap,float leak,float capture){
 if(melt>0.f){
  float cap=porosity*root*frost;
  float excess=std::min(melt,std::max(s.water*root*frost+melt-cap,0.f));
  s.runoff+=excess; // C# adds melt runoff before and after capture
  s.water=add_water(s.water,melt-excess,root*frost);
  float captured=0.f;
  if(capture>0.f&&excess>0.f){captured=std::max(0.f,std::min(excess,capture-s.surface));s.surface+=captured;}
  s.runoff+=excess-captured;
 }
 if(rain>0.f)incoming49b(s,rain,root,frost,porosity,capture);
 float drainage=std::max(leak*(s.water-fieldcap),0.f)*root*frost;
 s.leakage+=drainage;s.water=add_water(s.water,-drainage,root*frost);
 refill49b(s,porosity,root,frost,false);
 return s;
}
struct Evap49b {float pet,delivery,aet,evap;};
inline Evap49b evaporation49b(float water,float par,float tday,float root,float frost,float wilt,float transp,float ph,float critical,const float* slope=nullptr){
 float pet=potential_evap_401(par,tday,slope);
 float delivery=fwater(-1.f,-1.f,critical,153.f,ph);
 float aet=std::min(delivery*pet,water*root*frost);
 // AET - (double)Transpiration is double in C#.
 float evap=static_cast<float>(std::max(0.,std::min(static_cast<double>((water-wilt)*root*frost),std::max(0.,static_cast<double>(aet)-static_cast<double>(transp)))));
 return {pet,delivery,aet,evap};
}
inline Hydro49b monthend49b(Hydro49b s,float evap,float porosity,float root,float frost){
 s.water=add_water(s.water,-evap,root*frost);refill49b(s,porosity,root,frost,true);return s;
}
}
#endif
