#ifndef PNET401_HYDRO_02AC_V50_H
#define PNET401_HYDRO_02AC_V50_H
#include "pnet401_hydro_02ac_v49b.h"
namespace pnet401 {
struct Frozen50 {float water,depth,pct,last_below;};
inline Frozen50 frost50(Frozen50 s,float root,float above,bool enabled){
 if(!std::isfinite(root)||root<=0||above<0||above>1) throw std::invalid_argument("invalid frost drivers");
 if(enabled){
   float below=1.f-above, thaw=std::max(0.f,above-(1.f-s.last_below)), newly=std::max(0.f,below-s.last_below);
   if(above<1.f && newly>0.f){float nf=newly*root;s.pct=(s.depth*s.pct+nf*s.water)/(s.depth+nf);s.depth=root*below;}
   if(thaw>0.f){float existing=(1.f-s.last_below)*s.water, thawed=thaw*s.pct;
     float nw=(existing+thawed)/above;s.water+=(nw-s.water);s.depth=root*below;}
   s.last_below=below;
 }
 if(above>=1.f){s.pct=0.f;s.depth=0.f;}
 return s;
}
struct PressureTable50 {
 std::vector<float> table;
 PressureTable50(float a,float b,float porosity){
  if(!(a>0&&b>0&&porosity>0&&porosity<=1))throw std::invalid_argument("invalid pressure parameters");
  double wc=0.;float ph=std::numeric_limits<float>::max();
  while(ph>0.01){
   double tension=wc<=porosity? a*std::pow(wc,-b):0.;
   if(std::isinf(tension))ph=std::numeric_limits<float>::max();
   else {ph=static_cast<float>(tension*.1019977334);if(!std::isfinite(ph))throw std::runtime_error("pressure overflow");ph=static_cast<float>(std::nearbyint(static_cast<double>(ph)*100.)/100.);}
   table.push_back(ph);wc+=.01;
   if(table.size()>102)throw std::runtime_error("invalid pressure table length");
  }
 }
 float get(float water,bool evaporation=false)const{
  if(!std::isfinite(water)||water<0)throw std::invalid_argument("invalid water");
  double x=evaporation?static_cast<double>(water*100.f):static_cast<double>(water)*100.;
  double i=std::nearbyint(x);
  return i>=static_cast<double>(table.size())?0.f:table[static_cast<size_t>(i)];
 }
};
struct Transp50 {float transp,gross,net;};
inline Transp50 transp50(float gross,float net,float folresp,float jco2,float jh2o,float water,float root,float above,bool applied){
 if(!applied)return {0.f,0.f,0.f};
 float ratio=jco2/jh2o;
 if(!std::isfinite(ratio)||ratio<=0)throw std::invalid_argument("invalid WUE ratio");
 float t=static_cast<float>(0.01227*(gross/ratio));
 float cap=water*root*above;
 if(t>cap){t=cap;gross=(t/.01227f)*ratio;net=gross-folresp;}
 return {t,gross,net};
}
inline Hydro49b withdraw50(Hydro49b s,float transp,float root,float above,float porosity,bool applied){
 if(applied){s.water=add_water(s.water,-transp,root*above);refill49b(s,porosity,root,above,false);}return s;
}
inline float sum50(const std::vector<float>& x){double s=0.;for(float v:x)s+=v;return static_cast<float>(s);}
}
#endif
