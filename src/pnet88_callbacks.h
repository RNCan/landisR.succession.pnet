#pragma once
#include "pnet82_disturbance.h"
namespace pnet88 {
using namespace pnet82;
struct Callback {int id;S site,type,species;int age,requested,above;Loss live;DeadLoss dead;};
struct Observation {int id;S site,type,species;int age;bool killed;double fraction,wood_before,litter_before,wood_after,litter_after;P before,after;};
struct CallbackResult {Result totals;std::vector<Observation> observations;};
// Rows are in actual ALLOCATION order: partial (including zero), then kills.
// Each callback ID represents one visit, repeated visits must have new IDs.
// The journal contains no physiological states. Exact C# integer requests are
// evaluated against the authoritative floating-point cohort projection.
inline CallbackResult apply(Session& s,const std::vector<Callback>& events,const S& rng_state,double offset,bool regenerate=true,bool observe=true){
 s.valid();auto& e=s.engine;ck(!s.finished&&e.time<e.x.duration,"closed session");
 auto rng=e.rng;auto target=landis_rng::Stream::offset(offset);ck(target>=rng.draws,"RNG rewind");auto gap=target-rng.draws;rng.generator.discard(gap);rng.draws=target;ck(rng.encode()==rng_state,"RNG is not continuation");
 auto regen=e.x.regeneration;if(regenerate){ck(!regen.traits.empty(),"regeneration traits unavailable in legacy checkpoint");regen.enabled=true;}
 std::map<S,LandscapeSite> changed;std::set<std::pair<S,int>> seen;int group=0;S site,type;bool removing=false;CallbackResult result;auto& r=result.totals;r.external_draws=gap;
 for(const auto& a:events){ck(a.id>0&&a.id>=group&&a.age>0&&a.above>=0&&a.requested>=0,"invalid callback row");ck(a.type.rfind("disturbance:",0)==0,"invalid disturbance type");validate(a.live);for(auto f:{a.dead.woody,a.dead.litter})ck(std::isfinite(f)&&f>=0&&f<=1,"invalid pool loss");
  if(a.id!=group){group=a.id;site=a.site;type=a.type;seen.clear();removing=false;}
  ck(a.site==site&&a.type==type&&seen.emplace(a.species,a.age).second,"callback identity or duplicate cohort");
  auto it=changed.find(site);if(it==changed.end())it=changed.emplace(site,e.sites.at(site)).first;auto& z=it->second;
  auto c=std::find_if(z.cohorts.begin(),z.cohorts.end(),[&](const C& x){return x.sp()==a.species&&x.z.age==a.age;});ck(c!=z.cohorts.end(),"unknown callback cohort");auto& sp=e.x.d.species.at(a.species);int above=aboveground(c->z.bio,c->z.fol,F(sp,"FracBelowG"));ck(above==a.above,"callback biomass does not match authoritative PnET projection");bool kill=a.requested>=above;ck(kill||!removing,"partial callback after kill");removing|=kill;double f=kill?1.:double(a.requested)/above;
  Observation ob{a.id,site,type,a.species,a.age,kill,f,z.pools.woody.mass,z.pools.litter.mass,0,0,observe?pnet78::cohort(*c):P{},{}};
  // The death event queues regeneration; new cohorts appear after site growth.
  if(kill&&regenerate)regen.death(site,a.species,a.age,type=="disturbance:fire");
  reduce_dead(z,{double(float(a.dead.woody)),double(float(a.dead.litter))},r);allocate(z,*c,sp,e.last.aet,f,a.live);++r.allocations;
  if(kill){++r.killed;z.cohorts.erase(c);if(std::none_of(z.cohorts.begin(),z.cohorts.end(),[&](const C& x){return x.sp()==a.species;})){auto sl=std::find(z.slots.begin(),z.slots.end(),species_key(e.x.d,a.species));ck(sl!=z.slots.end(),"missing species slot");z.free.push_back(int(sl-z.slots.begin()));*sl=nullptr;}}
  else{c->z.bio*=float(1.-f);c->z.fol*=float(1.-f);if(observe)ob.after=pnet78::cohort(*c);if(a.requested)++r.partial;}
  ob.wood_after=z.pools.woody.mass;ob.litter_after=z.pools.litter.mass;if(observe)result.observations.push_back(std::move(ob));
 }
 r.affected=int(changed.size());for(auto& a:changed)e.sites.at(a.first)=std::move(a.second);e.x.regeneration=std::move(regen);e.rng=std::move(rng);return result;
}
}
