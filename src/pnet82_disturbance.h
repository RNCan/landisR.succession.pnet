#pragma once
#include "pnet81_projection.h"
namespace pnet82 {
using namespace pnet81;
struct Loss {float wood=0,root=0,fol=0;};
struct Edit {S at,sp;int age,reduction;};
struct DeadLoss {double woody=0,litter=0;};
// 0: legacy; 1: once per site; 2: each biomass callback (including zero); 3: age-only kills.
struct Result {int killed=0,partial=0,allocations=0,affected=0;uint64_t external_draws=0;double dead_woody_lost=0,dead_litter_lost=0;};
inline void reduce_dead(LandscapeSite& s,DeadLoss l,Result& r){r.dead_woody_lost+=s.pools.woody.reduce(l.woody);r.dead_litter_lost+=s.pools.litter.reduce(l.litter);}

inline void validate(Loss l){for(float v:{l.wood,l.root,l.fol})ck(std::isfinite(v)&&v>=0&&v<=1,"invalid live biomass loss fraction");}
inline void allocate(LandscapeSite& s,C& c,const P& sp,const pnet73::Aet& aet,double fraction,Loss l){
 auto& z=c.z;float below=F(sp,"FracBelowG");
 float wood=float((1.f-l.wood)*float(std::nearbyint(double((1.f-below)*z.bio)))*fraction);
 float root=float((1.f-l.root)*float(std::nearbyint(double(below*z.bio)))*fraction);
 float fol=float((1.f-l.fol)*z.fol*fraction);
 ck(std::isfinite(wood+root+fol)&&wood>=0&&root>=0&&fol>=0&&double(wood+root)<2147483648.&&double(fol)<2147483648.,"invalid disturbance allocation");
 s.pools.woody.add(wood,F(sp,"KWdLit"));s.pools.woody.add(root,F(sp,"KWdLit"));pnet73::add_litter(s.pools,aet,fol,F(sp,"FolLignin"));z.ws+=int(wood+root);z.fs+=int(fol);
}
inline Result prepare(Session& s,const S& state,double offset,const std::vector<Edit>& edits,Loss l,const std::map<S,DeadLoss>& dead={},int mode=0,const std::map<S,Loss>& live={}){
 s.valid();ck(!s.finished&&s.engine.time<s.engine.x.duration,"closed session");validate(l);
 auto& e=s.engine;auto target=landis_rng::Stream::offset(offset);ck(target>=e.rng.draws,"external RNG rewind");
 // Verify the incoming state is the actual continuation, not a reseed or mismatched offset.
 auto rng=e.rng;auto gap=target-rng.draws;rng.generator.discard(gap);rng.draws=target;ck(rng.encode()==state,"external RNG state is not the continuation of PnET RNG");
 std::map<S,LandscapeSite> changed;std::map<S,std::map<std::pair<S,int>,int>> requests;
 for(auto a:edits){ck(a.reduction>0&&e.sites.count(a.at),"invalid cohort reduction");ck(requests[a.at].emplace(std::make_pair(a.sp,a.age),a.reduction).second,"duplicate cohort reduction");}
 ck(mode>=0&&mode<=3,"invalid disturbance mode");ck(mode!=0||dead.empty(),"legacy mode cannot reduce dead pools");
 for(const auto& a:dead){ck(e.sites.count(a.first),"unknown affected site");for(double f:{a.second.woody,a.second.litter})ck(std::isfinite(f)&&f>=0&&f<=1,"invalid dead pool loss");requests.try_emplace(a.first);}
 if(mode!=0)for(const auto& a:requests)ck(dead.count(a.first),"changed site missing from affected sites");
 for(const auto& a:live){ck(requests.count(a.first),"live loss site not affected");validate(a.second);}
 Result r;r.external_draws=gap;r.affected=int(requests.size());
 for(auto& req:requests){auto at=req.first;auto site=e.sites.at(at);std::vector<size_t> kill;DeadLoss dl=mode?dead.at(at):DeadLoss{};
 if(mode==2||mode==3)dl={double(float(dl.woody)),double(float(dl.litter))}; // C# Float.Parse before pool callback
 if(mode==1)reduce_dead(site,dl,r);
 auto allocation=[&](C& c,const P& sp,double f){if(mode==2||mode==3)reduce_dead(site,dl,r);allocate(site,c,sp,e.last.aet,f,live.count(at)?live.at(at):l);++r.allocations;};
 for(size_t i=0;i<site.cohorts.size();++i){auto& c=site.cohorts[i];auto it=req.second.find({c.sp(),c.z.age});auto& sp=e.x.d.species.at(c.sp());if(it==req.second.end()){if(mode==2)allocation(c,sp,0.);continue;}int old=aboveground(c.z.bio,c.z.fol,F(sp,"FracBelowG"));int d=it->second;ck(d<=old,"reduction exceeds aboveground biomass");req.second.erase(it);
 if(d==old)kill.push_back(i);else{ck(mode!=3,"age-only disturbance cannot partially reduce a cohort");double f=double(d)/old;allocation(c,sp,f);c.z.bio*=float(1.-f);c.z.fol*=float(1.-f);ck(aboveground(c.z.bio,c.z.fol,F(sp,"FracBelowG"))>0,"partial reduction leaves zero projected biomass");++r.partial;}}
 ck(req.second.empty(),"unknown cohort reduction");
 // Match C# order: partial reductions first, then removals in cohort enumeration order.
 for(size_t i:kill){auto& c=site.cohorts[i];allocation(c,e.x.d.species.at(c.sp()),1.);++r.killed;
  if(std::none_of(site.cohorts.begin(),site.cohorts.end(),[&](const C& x){size_t j=&x-site.cohorts.data();return x.sp()==c.sp() && (j>i || !std::binary_search(kill.begin(),kill.end(),j));})){auto it=std::find(site.slots.begin(),site.slots.end(),c.species_name);ck(it!=site.slots.end(),"species slot");site.free.push_back(int(it-site.slots.begin()));*it=nullptr;}}
 for(auto it=kill.rbegin();it!=kill.rend();++it)site.cohorts.erase(site.cohorts.begin()+*it);
 changed.emplace(at,std::move(site));}
 // Commit only after all requests have passed validation.
 for(auto& x:changed){e.sites.at(x.first)=std::move(x.second);}
 e.rng=std::move(rng);return r;
}
}
