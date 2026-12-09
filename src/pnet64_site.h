#ifndef PNET02AC_COUPLED_V64_H
#define PNET02AC_COUPLED_V64_H
#include "pnet401_hydro_02ac_v50.h"
#include <memory>
#include "pnet401_thermal_02ac_v51.h"
#include "pnet02ac_flux_PSN_v42.h"
namespace pnet02ac_v64 {
using namespace pnet401;
// Historical C# ordering: thermal uses previous snow and water, then snow/rain,
// then per-visit infiltration, allocation, LAI/light, FWater/PSN and withdrawal.
struct Site {
 Hydro49b hydro; Frozen50 frozen; float snow, canopy, par=0, above=1, leak=0;
 float root,por,a,b; std::shared_ptr<const PressureTable50> pressure; int winter=0;
 SnowRain401 weather{}; std::vector<std::vector<float>> lai, tr;
 Site(float w,float surf,float depth,float pct,float below,float sn,float can,float r,float p,float aa,float bb,int n,std::shared_ptr<const PressureTable50> shared_pressure={}):
 hydro{w,surf,0,0},frozen{w,depth,pct,below},snow(sn),canopy(can),root(r),por(p),a(aa),b(bb),pressure(shared_pressure?std::move(shared_pressure):std::make_shared<const PressureTable50>(aa,bb,p)),lai(n),tr(n) {}
 void begin(int month,float t,float prec,float sub,float intercept,float loss,int events,float par0,float thaw,float leakage,bool enabled,const SnowClimate401* prepared=nullptr){
  above=thaw;leak=leakage; frozen=frost50(frozen,root,above,enabled);hydro={frozen.water,hydro.surface,0,0};
  weather=snow_rain_401(snow,t,prec,month,sub,intercept,canopy,loss,events,prepared);snow=weather.snow_after;par=par0;
  for(size_t c=0;c<lai.size();++c){lai[c].assign(5,0);tr[c].assign(5,0);}
 }
 Thermal51 thermal(const std::vector<Climate51>& climate,size_t m,float moss,float fs,float lambda,float ctheta,float ld,float base,const ThermalClimate51* prepared=nullptr,bool profile=true){
  auto z=thermal51(climate,m,winter,snow,hydro.water,por,moss,fs,lambda,ctheta,root,ld,base,prepared,profile);winter=z.winter;return z;
 }
 void infiltrate(int count,float fc,float capture,int visits=10){
  if(count<0||visits<=0)throw std::invalid_argument("v52 event count");
  hydro=visit49b(hydro,weather.melt/static_cast<float>(visits),count?weather.event_rain:0.f,count,root,above,por,fc,leak,capture,0.f,false);
 }
 float prefix(int ci,int ix)const {float s=0;for(int i=0;i<ix;++i)s+=lai[ci][i];return s;}
 float optical(int ci,int ix,float foliage,float slwmax,float slwdel,float k){
  // Zero foliage: the original denominator is SLWmax and exp(-k*0)=1.
  // Leave exceptional parameters on the original validated path.
  if(foliage==0.f&&slwmax>0.f&&std::isfinite(slwmax)&&std::isfinite(slwdel*ix)&&std::isfinite(k)){
    lai[ci][ix]=foliage;par*=1.f;return foliage;
  }
  float maxlai=static_cast<float>(std::max(0.01,static_cast<double>(25.f-prefix(ci,ix))));
  float z=(1.f/5.f)*foliage/(slwmax-slwdel*ix*(1.f/5.f)*foliage);
  z=foliage>0&&z<=0?maxlai/(5-ix):std::min(maxlai,z);
  if(!std::isfinite(z)||z<0)throw std::runtime_error("v52 LAI invalid");
  lai[ci][ix]=z;par*=static_cast<float>(std::exp(static_cast<double>(-k*z)));return z;
 }
 float ph()const{return pressure->get(hydro.water);}
 float capacity()const{return hydro.water*root*above;}
 void withdraw(int ci,int ix,float transp,bool active){tr[ci][ix]=transp;hydro=withdraw50(hydro,transp,root,above,por,active);}
 float total_transp()const{float s=0;for(auto& x:tr)s+=sum50(x);return s;}
 Evap49b finish(float tday,float wilt,float fc,const float* slope=nullptr){
  canopy=0;for(auto& x:lai)canopy+=sum50(x);if(snow>0)par=0;
  Evap49b e{};if(above>0){float frost=std::min(1.f,(root-frozen.depth)/root);e=evaporation49b(hydro.water,par,tday,root,frost,wilt,total_transp(),pressure->get(hydro.water,true),pressure->get(fc*.75f),slope);}
  hydro=monthend49b(hydro,e.evap,por,root,above);frozen.water=hydro.water;return e;
 }
};
}
#endif
