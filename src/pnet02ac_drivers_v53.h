#ifndef PNET02AC_DRIVERS_V53_H
#define PNET02AC_DRIVERS_V53_H
#include <cmath>
#include <algorithm>
#include <stdexcept>
namespace pnet02ac_v53 {
struct Input {
 float co2;
 float tmin;
 float tday;
 float tave;
 float dayspan;
 float daylength;
 float halfsat;
 float co2halfsateff;
 float longevity;
 float psnagered;
 float foln;
 float maxfoln;
 float folnshape;
 float dvpd1;
 float dvpd2;
 float amaxa;
 float amaxb;
 float co2amaxbeff;
 float ftemp;
 float ftemprespday;
 float o3cum;
 float o3month;
 float o3coeff;
 float lasto3;
 float layer;
 float layers;
 float h3;
 float h4;
 int age, sensitivity, imax; bool active; float par, fw, fwaterozone, foliage, lai;
};
struct Output {
 float adjhalfsat=0;
 float frad=0;
 float fage=0;
 float adjfoln=0;
 float fwaterozone=0;
 float cimod=0;
 float vpd=0;
 float dvpd=0;
 float amaxbco2=0;
 float jh2obase=0;
 float fozone=0;
 float cica=0;
 float cielev=0;
 float delamaxci=0;
 float jco2=0;
 float jh2o=0;
 float amax=0;
 float refnet=0;
 float ftempnet=0;
 float ftempresp=0;
 float nonozone=0;
 float gwv=0;
 float o3effect=0;
};
inline float vp(float t){return .61078f*static_cast<float>(std::exp(static_cast<double>(t<0?21.87456f*t/(t+265.5f):17.26939f*t/(t+237.3f))));}
// Values depending only on monthly climate and species parameters.
struct ClimateDrivers {float adjhalfsat,vpd,dvpd,jh2obase,amaxbco2;};
inline ClimateDrivers climate_drivers(const Input& x){
 ClimateDrivers z{};
 float intercept=x.halfsat-350*x.co2halfsateff;
 z.adjhalfsat=x.co2halfsateff*x.co2+intercept;
 z.vpd=vp(x.tday)-vp(x.tmin);
 z.dvpd=std::max(0.f,1.f-x.dvpd1*static_cast<float>(std::pow(static_cast<double>(z.vpd),static_cast<double>(x.dvpd2))));
 z.jh2obase=static_cast<float>(.239*(z.vpd/(8314.47*(x.tmin+273))));
 float slope=static_cast<float>(((x.co2amaxbeff-1.0)*x.amaxb)/200.0);
 float b=static_cast<float>(-1.0*(((x.co2amaxbeff-1.0)*1.75)-1.0)*x.amaxb);
 z.amaxbco2=slope*x.co2+b;
 return z;
}
inline float age_response(int age,float longevity,float psnagered){return std::max(0.f,1.f-static_cast<float>(std::pow(static_cast<double>(age/longevity),static_cast<double>(psnagered))));}
inline Output predict(const Input& x,const ClimateDrivers& cached,float fage,bool diagnostics=true){
 Output z;
 z.adjhalfsat=cached.adjhalfsat;z.vpd=cached.vpd;z.dvpd=cached.dvpd;z.jh2obase=cached.jh2obase;z.amaxbco2=cached.amaxbco2;
 z.frad=x.par/(x.par+z.adjhalfsat);
 z.fage=fage;
 z.adjfoln=x.foln+(x.maxfoln-x.foln)*(x.folnshape==0.f?1.f:static_cast<float>(std::pow(static_cast<double>(z.frad),static_cast<double>(x.folnshape))));
 z.fwaterozone=x.fwaterozone;z.cimod=x.fwaterozone;
 if(x.o3cum>0){double a,b;switch(x.sensitivity){case 0:a=-.0176;b=.0118;break;case 1:a=-.021;b=.0087;break;case 2:a=-.0148;b=.0062;break;default:throw std::invalid_argument("v53 ozone sensitivity");}z.cimod=std::min(static_cast<float>(x.fwaterozone+(a*x.fwaterozone+b)*x.o3cum),1.f);}
 z.fozone=1.f;
 z.o3effect=0.f;
 if(!x.active)return z;
 z.cica=-.075f*z.adjfoln+.875f;
 float mod=z.cica*z.cimod;z.cielev=x.co2*mod;
 z.delamaxci=std::max(0.f,(z.cielev-40.f)/(z.cielev+2*40.f)*(350.f+2*40.f)/(350.f-40.f));
 float v=static_cast<float>(8314.47*(x.tmin+273)/101.3);
 z.jco2=static_cast<float>(.139*((x.co2-z.cielev)/v)*.00001);
 z.jh2o=z.jh2obase*z.cimod;
 z.amax=z.delamaxci*(x.amaxa+z.amaxbco2*z.adjfoln);
 z.refnet=x.dayspan*(z.amax*z.dvpd*x.daylength*12.f)/1000000000;
 z.ftempnet=x.ftemp*z.refnet;
 if(diagnostics||x.o3month>0){
 z.nonozone=(1.f/x.imax)*x.fw*z.frad*z.fage*z.ftempnet*x.foliage;
 float ground=z.nonozone*1000000.f*(1.f/12.f)*(1.f/(x.daylength*x.dayspan));
 float leaf=0;if(ground>0&&x.lai>0){leaf=ground*(1.f/x.lai);if(std::isinf(leaf))leaf=0;}
 float gwvmol=static_cast<float>(leaf/(x.co2-z.cielev)*1.6*1000);
 z.gwv=static_cast<float>(gwvmol/(444.5-1.3667*x.tave)*10);
 if(x.o3month>0){float k=.0026f*x.o3coeff;float prof=static_cast<float>(.6163+.00105*x.foliage);float rel=x.layer/x.layers;float r=std::min(1.f,1.f-(rel*prof)*(rel*prof)*(rel*prof));z.o3effect=std::min(1.f,x.lasto3+k*z.gwv*x.o3month*r);z.fozone=1.f-z.o3effect;}
 }
 z.ftempresp=x.ftemprespday*x.dayspan*(3600*24)*12.f/1000000000*z.amax;
 return z;
}
inline Output predict(const Input& x,const ClimateDrivers& cached){return predict(x,cached,age_response(x.age,x.longevity,x.psnagered));}
inline Output predict(const Input& x){return predict(x,climate_drivers(x));}
}
#endif
