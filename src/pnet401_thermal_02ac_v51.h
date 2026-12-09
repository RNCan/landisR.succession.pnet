#ifndef PNET401_THERMAL_02AC_V51_H
#define PNET401_THERMAL_02AC_V51_H
#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#include <stdexcept>
namespace pnet401 {
struct Climate51 {float t,prec,days; int month;};
struct Thermal51 {int winter; float density,snow_depth,lambda_snow,heat_snow,ks_snow,damping_snow,dr_snow,dr_moss,ga,fa,lambda_theta,diffusivity,d,annual_t,annual_p,amplitude; int max_month; float top,above,leak_reduction,leak; std::vector<float> depth,temp;};
// Climate-only statistics, summed in the historical order for each window.
struct ThermalClimate51 {float annual_t,annual_p,amplitude;int max_month;};
inline ThermalClimate51 thermal_climate51(const std::vector<Climate51>& data,size_t m){
 size_t first=m<12?0:m-11,count=m<12?std::min<size_t>(12,data.size()):12;
 float ts=0,ps=0,tmax=std::numeric_limits<float>::lowest(),tmin=std::numeric_limits<float>::max();int max_month=0;
 for(size_t z=first;z<first+count;++z){ts+=data[z].t;ps+=data[z].prec;if(data[z].t>tmax){tmax=data[z].t;max_month=data[z].month;}if(data[z].t<tmin)tmin=data[z].t;}
 return {ts/static_cast<float>(count),ps/static_cast<float>(count),(tmax-tmin)/2.f,max_month};
}
inline Thermal51 thermal51(const std::vector<Climate51>& data,size_t m,int winter,float snow,float water,float porosity,float moss,float fs,float lambda_s,float ctheta,float root,float leakage_depth,float leak_base,const ThermalClimate51* prepared=nullptr,bool profile=true){
 if(data.empty()||m>=data.size()||root<=0||porosity<=0||ctheta<=0||leakage_depth<0||snow<0||water<0||winter<0)throw std::invalid_argument("thermal drivers");
 const float omega=static_cast<float>(3.14159265358979323846)*2.f/12.f, la=2.25f,lw=51.51f;
 const auto& v=data[m]; Thermal51 r{};
 if(v.t<=0||snow>0)winter+=static_cast<int>(v.days);else winter=0;
 r.winter=winter;r.density=165.f+1.3f*winter;
 r.snow_depth=1000.f*(snow/1000.f)/r.density;
 r.lambda_snow=static_cast<float>(.023f+((.0000775*r.density)+(.000001105*std::pow(static_cast<double>(r.density),2)))*(2.29f-.023f))*3.6f*24.f;
 r.heat_snow=2090.f*r.density/1000.f;
 r.ks_snow=1000000.f/86400.f*(r.lambda_snow/r.heat_snow);
 r.damping_snow=static_cast<float>(std::sqrt(static_cast<double>((2.f*r.ks_snow)/omega)));
 r.dr_snow=r.snow_depth>0?static_cast<float>(std::exp(static_cast<double>(-1.f*r.snow_depth*r.damping_snow))):1.f;
 float moss_diff=432.f/2500.f, damping_moss=static_cast<float>(std::sqrt(static_cast<double>((2.f*moss_diff)/omega)));
 r.dr_moss=static_cast<float>(std::exp(static_cast<double>(-1.f*moss*damping_moss)));
 r.ga=.035f+.298f*(water/porosity);
 r.fa=((2.f/3.f)/(1.f+r.ga*((la/lw)-1.f)))+((1.f/3.f)/(1.f+(1.f-2.f*r.ga)*((la/lw)-1.f)));
 r.lambda_theta=(fs*(1.f-porosity)*lambda_s+r.fa*(porosity-water)*la+water*lw)/(fs*(1.f-porosity)+r.fa*(porosity-water)+water);
 float D=r.lambda_theta/ctheta;r.diffusivity=D*1000000.f/86400.f;
 r.d=static_cast<float>(std::sqrt(static_cast<double>(2.f*r.diffusivity/omega)));
 if(!(r.d>0.f))throw std::invalid_argument("thermal diffusivity");
 const auto cl=prepared?*prepared:thermal_climate51(data,m);
 r.annual_t=cl.annual_t;r.annual_p=cl.annual_p;r.amplitude=cl.amplitude;r.max_month=cl.max_month;
 float max_depth=root+leakage_depth;r.top=max_depth/1000.f;
 for(float z=0;z<=static_cast<double>(max_depth)/1000.0;z+=.25f){
  float drz=static_cast<float>(std::exp(static_cast<double>(-1.f*z*r.d)));
  float arg=omega*(v.month+(r.max_month+1))-z/r.d;
  float zt=static_cast<float>(r.annual_t+r.amplitude*r.dr_snow*r.dr_moss*drz*std::sin(static_cast<double>(arg)));
  if(profile){r.depth.push_back(z);r.temp.push_back(zt);}
  if(zt<=0&&z<r.top){r.top=z;if(!profile)break;}
 }
 r.above=std::min(1.f,(r.top*1000.f)/root);r.leak_reduction=1.f;
 if(r.top*1000.f<root+leakage_depth){if(r.top*1000.f<root)r.leak_reduction=0.f;else r.leak_reduction=(std::min(r.top*1000.f,leakage_depth)-root)/(leakage_depth-root);}
 r.leak=leak_base*r.leak_reduction;return r;
}
}
#endif
