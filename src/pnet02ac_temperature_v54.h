#ifndef PNET02AC_TEMPERATURE_V54_H
#define PNET02AC_TEMPERATURE_V54_H
#include <cmath>
#include <algorithm>
#include <vector>
#include <stdexcept>
namespace pnet02ac_v54 {
struct TemperatureInput {float tmin,tday,tave,day,night,psnmin,psnopt,psnmax,q10,bfolresp,maintresp; bool dtemp,wythers;};
struct TemperatureOutput {float psn,weighted,maintenance,folresp;};
inline float q10factor(float q,float t,float opt) {return static_cast<float>(std::pow(static_cast<double>(q),static_cast<double>((t-opt)/10.f)));}
inline float parabola(float t,float lo,float hi){return ((hi-t)*(t-lo))/static_cast<float>(std::pow(static_cast<double>((hi-lo)/2.f),2.0));}
inline TemperatureOutput temperature(const TemperatureInput& x){
 TemperatureOutput z{};
 if(x.dtemp){if(x.tday<x.psnmin||x.tday>x.psnmax)z.psn=0.f;else if(x.tday<=x.psnopt)z.psn=std::max(0.f,parabola(x.tday,x.psnmin,x.psnopt+(x.psnopt-x.psnmin)));else z.psn=std::max(0.f,parabola(x.tday,x.psnopt+(x.psnopt-x.psnmax),x.psnmax));}
 else {if(x.tday<x.psnmin)z.psn=0.f;else if(x.tday>x.psnopt)z.psn=1.f;else z.psn=parabola(x.tday,x.psnmin,x.psnopt+(x.psnopt-x.psnmin));}
 const float d=q10factor(x.q10,x.tday,x.psnopt),n=q10factor(x.q10,x.tmin,x.psnopt);
 z.weighted=std::min(1.f,(d*x.day+n*x.night)/(x.day+x.night));z.maintenance=x.maintresp*z.weighted;
 float base=x.bfolresp,q=x.q10;if(x.wythers){base=.138071f-.0024519f*x.tave;float midpoint=(x.tave+x.psnopt)/2.f;q=3.22f-.046f*midpoint;}
 z.folresp=base*q10factor(q,x.tave,x.psnopt);return z;
}
// One state per sorted subcanopy position, reset once at Grow entry, not monthly.
struct Ozone {std::vector<float> memory;float cumulative=0.f,dose=0.f;explicit Ozone(int n):memory(n,0.f){} void begin(float next){dose=std::max(0.f,next-cumulative);cumulative=next;} float before(int layer)const{return memory.at(layer-1);}void after(int layer,float value){memory.at(layer-1)=value;}};
}
#endif
