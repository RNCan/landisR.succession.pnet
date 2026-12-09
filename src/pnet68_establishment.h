#pragma once
#include "pnet59_audit.h"
#include "pnet401_core.h"
namespace pnet68 {
using namespace pnet59;
struct Species {S name;float tmin,tmax,half,co2,h3,h4,moist,rad;};
inline std::vector<Species> read_species(const S& path){
 std::ifstream in(path);ck(bool(in),"species parameter file");S line;std::vector<Species> sp;V header;
 while(std::getline(in,line)){std::istringstream ss(line);V a;S v;while(ss>>v)a.push_back(v);if(a.empty())continue;if(a[0]=="PnETSpeciesParameters"){header=a;continue;}if(header.empty()||a[0].substr(0,2)==">>")continue;
 ck(a.size()==header.size(),"species parameter row");auto get=[&](S k){auto i=std::find(header.begin(),header.end(),k);ck(i!=header.end(),"species parameter "+k);return std::stof(a[i-header.begin()]);};sp.push_back({a[0],get("PsnTMin"),get("PsnTMax"),get("HalfSat"),get("CO2HalfSatEff"),get("H3"),get("H4"),get("EstMoist"),get("EstRad")});}
 ck(sp.size()==16,"species coverage");return sp;
}
struct Factors{float water,rad,pest;};
inline Factors monthly(const Species& s,float co2,float par,float ph,float h1,float h2){
 float intercept=s.half-350.f*s.co2,half=s.co2*co2+intercept;
 float frad=par/(par+half);float fw=pnet401::fwater(h1,h2,s.h3,s.h4,ph);
 float rad=static_cast<float>(std::min(1.,std::pow(double(frad),2.)*(1./std::pow(double(s.rad),2.))));
 float water=static_cast<float>(std::min(1.,std::pow(double(fw),2.)*(1./std::pow(double(s.moist),2.))));
 return {water,rad,std::min(1.f,rad*water)};
}
struct Acc {float water=0,rad=0;int count=0;std::vector<Factors> season;
 void december(){size_t start=season.size()>3?1:0,end=std::min(season.size(),start+3);for(size_t i=start;i<end;i++){water+=season[i].water;rad+=season[i].rad;count++;}season.clear();}
};
struct Establishment {std::vector<Species> species;std::vector<Acc> acc;std::map<S,bool> decisions;
 explicit Establishment(const S& path):species(read_species(path)),acc(species.size()){}
 void month(Report& r,const std::vector<Row>& b,int y,int m,float tmin,float tmax,float co2,float par,float ph,float h1,float h2){
 auto refs=ev(b,"ESTABLISH_MONTH",y,m);std::map<S,const Row*> obs;for(auto q:refs)ck(obs.emplace(q->key,q).second,"duplicate month species");
 for(size_t i=0;i<species.size();i++){auto& s=species[i];S tag=std::to_string(y)+"/"+std::to_string(m)+"/"+s.name;bool eligible=tmin>s.tmin&&tmax<s.tmax;auto it=obs.find(s.name);r.eq("est_month_eligible",tag,eligible,it!=obs.end());if(eligible){auto a=monthly(s,co2,par,ph,h1,h2);acc[i].season.push_back(a);if(it!=obs.end()){auto q=parse(it->second->payload);r.cmp("est_month_water",tag,hf(a.water),q.at("fwater"));r.cmp("est_month_rad",tag,hf(a.rad),q.at("frad"));r.cmp("est_month_pest",tag,hf(a.pest),q.at("pest"));}}if(m==12)acc[i].december();}
 }
 template<class Draw> void finish(Report& r,const std::vector<Row>& b,bool partial,Draw draw){auto refs=ev(b,"ESTABLISH_FINAL");ck(refs.size()==species.size(),"final species count");for(size_t i=0;i<species.size();i++){auto& s=species[i];auto& a=acc[i];auto q=parse(refs[i]->payload);S tag=s.name;ck(refs[i]->key==tag,"final species order");float water=a.count?a.water/a.count:0.f,rad=a.count?a.rad/a.count:0.f,pest=water*rad; if(partial)pest=f(q.at("pest"));else{r.eq("est_final_count",tag,a.count,std::stoi(q.at("count")));r.cmp("est_final_water",tag,hf(water),q.at("fwater"));r.cmp("est_final_rad",tag,hf(rad),q.at("frad"));r.cmp("est_final_pest",tag,hf(pest),q.at("pest"));}bool yes=pest>static_cast<float>(draw(0,1,true));decisions[s.name]=yes;r.eq(partial?"est_decision_partial":"est_decision_predicted",tag,yes,std::stoi(q.at("established")));}}
};
}
