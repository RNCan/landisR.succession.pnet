#pragma once
#include "pnet82_disturbance.h"
namespace pnet86 {
using namespace pnet82;
struct ClimateEdit {S eco;int year,month;float tmin,tmax,par,co2,o3,prec;};
struct SpeciesEdit {S sp,parameter;float value;};
struct DefolEdit {S site,sp;int age;float fraction;};
struct Plant {S site,sp;};
// All input changes validated before commit. At a succession boundary only.
inline void forcing(Session& s,const std::vector<ClimateEdit>& climate,const std::vector<SpeciesEdit>& species,const std::vector<DefolEdit>& defol,const std::vector<Plant>& plants,const std::vector<S>& exclusions){
 s.valid();auto& e=s.engine;auto& d=e.x.d;ck(!s.finished&&e.time<e.x.duration,"closed session");
 std::map<std::pair<S,S>,std::vector<float>> cm;std::map<S,P> sm;
 auto df=d.cohort_defol;auto pl=d.planting;auto ex=d.excluded;int t=e.time+e.x.step;
 for(auto a:climate){ck(a.year>=e.x.year+e.time&&a.year<e.x.year+e.x.duration&&a.month>=1&&a.month<=12,"climate update is not future climate");auto key=std::make_pair(a.eco,std::to_string(a.year)+";"+std::to_string(a.month));auto c=d.climate.at(key);for(float f:{a.tmin,a.tmax,a.par,a.co2,a.o3,a.prec})ck(std::isfinite(f),"nonfinite climate");ck(a.tmin<=a.tmax&&a.par>=0&&a.co2>0&&a.o3>=0&&a.prec>=0,"invalid climate");c[0]=a.tmin;c[1]=a.tmax;c[2]=.5f*(a.tmin+a.tmax);c[3]=a.par;c[4]=a.co2;c[5]=a.o3;c[6]=a.prec;c[7]=.5f*(a.tmax+c[2]);ck(cm.emplace(key,c).second,"duplicate climate row");}
 std::set<std::pair<S,S>> sk;for(auto a:species){ck(std::isfinite(a.value)&&sk.emplace(a.sp,a.parameter).second,"invalid/duplicate species update");ck(a.parameter=="EstRad"||a.parameter=="EstMoist"||a.parameter=="MaxPest"||a.parameter=="ColdTol"||a.parameter=="AmaxA"||a.parameter=="AmaxB","unsupported dynamic species field");if(a.parameter=="EstRad"||a.parameter=="EstMoist")ck(a.value>0,"establishment scale must be positive");if(a.parameter=="MaxPest")ck(a.value>=0&&a.value<=1,"establishment probability bounds");if(!sm.count(a.sp))sm.emplace(a.sp,d.species.at(a.sp));sm.at(a.sp).at(a.parameter)=hf(a.value);}
 std::set<std::tuple<int,S,S,int>> keys;for(auto a:defol){auto& site=e.sites.at(a.site);ck(std::count_if(site.cohorts.begin(),site.cohorts.end(),[&](const C& c){return c.sp()==a.sp&&c.z.age==a.age;})==1,"defoliation cohort absent or ambiguous");auto k=std::make_tuple(t,a.site,a.sp,a.age);ck(keys.insert(k).second,"duplicate defoliation row");df[k]=pnet76::validate_defol(a.fraction);}
 for(auto a:plants){ck(e.sites.count(a.site)&&d.species.count(a.sp),"invalid planting cell or species");pl.emplace(a.site,a.sp);}for(auto a:exclusions){ck(e.sites.count(a),"invalid excluded cell");ex.insert(a);}
 for(auto& a:cm){d.climate.at(a.first)=std::move(a.second);}
 for(auto& a:sm){d.species.at(a.first)=std::move(a.second);}
 d.cohort_defol=std::move(df);d.planting=std::move(pl);d.excluded=std::move(ex);
}
}
