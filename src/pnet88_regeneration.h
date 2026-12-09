#pragma once
// Derived from LANDIS-II Foundation Library-Succession tag v8, Reproduction.cs
// and FormOfReproduction.cs (Apache-2.0). Deferred flags, not immediate birth.
#include <set>
#include <map>
#include <string>
#include <landisR/ward_recruitment.hpp>
namespace pnet88 {
struct Traits {int maturity=0,min_age=0,max_age=0;double probability=0;std::string fire="none";};
using Key=std::pair<std::string,std::string>;
struct Regeneration {
 std::map<std::string,Traits> traits;
 std::set<Key> resprout,serotiny;
 bool enabled=false;
 void death(const std::string& site,const std::string& species,int age,bool fire){
  const auto& t=traits.at(species);
  if(fire&&t.fire=="serotiny") {if(age>=t.maturity)serotiny.emplace(site,species);}
  else if((!fire||t.fire=="resprout")&&landis_recruitment::sprout_age(age,t.min_age,t.max_age))resprout.emplace(site,species);
 }
};
// PnET's resource and planting delegates always return true. The establishment
// delegate uses the already calculated per-site decision. One call to Core
// GenerateUniform per eligible vegetative species; caller controls the stream.
// Planting suppresses serotiny, but NOT vegetative reproduction. A success in
// any mode suppresses seed reproduction for the entire site.
template<class Species,class Resource,class Establish,class Plant,class Draw,class Add>
bool reproduce(Regeneration& r,const std::string& site,const Species& order,
 bool excluded,Resource resource,Establish establish,Plant planted,Draw draw,Add add){
 if(excluded)return true; // original Reproduce returns before clearing flags
 bool plant=false,sero=false,sprout=false;
 for(const auto& sp:order)if(planted(sp)){add(sp,"plant");plant=true;}
 for(const auto& sp:order){bool selected=r.serotiny.erase({site,sp})!=0;
  if(!plant&&selected&&resource(sp)&&establish(sp)){add(sp,"serotiny");sero=true;}}
 for(const auto& sp:order){bool selected=r.resprout.erase({site,sp})!=0;
  if(!sero&&selected&&resource(sp)&&draw()<r.traits.at(sp).probability){add(sp,"resprout");sprout=true;}}
 return plant||sero||sprout;
}
}
