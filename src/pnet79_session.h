#pragma once
#include "pnet78_engine.h"
namespace pnet79 {
using namespace pnet78;
struct Phase {int time; uint64_t start,reproduction,end; int added,merged;};
struct Session {
 Engine engine; Sink sink; bool failed=false, finished=false; std::vector<Phase> phases;
 Session(Inputs inputs,S trace):engine(std::move(inputs)),sink(trace){
   for(int t=engine.x.step;t<=engine.x.duration;t+=engine.x.step)for(auto n:engine.nb)sink.event(t,"NEIGHBOR","","",pnet69::loc({n.row,n.col}),hd(n.distance),"");
   engine.build(sink);phases.push_back({0,0,engine.rng.draws,engine.rng.draws,0,0});flush();
 }
 struct ResumeTag {};
 Session(Inputs inputs,S trace,ResumeTag):engine(std::move(inputs)),sink(trace){}
 void flush(){if(sink.enabled){sink.out.flush();ck(bool(sink.out),"trace write failed");}}
 void valid()const{ck(!failed,"session failed; rebuild before continuing");}
 Phase step(){valid();ck(!finished&&engine.time<engine.x.duration,"scenario complete or closed");try{auto start=engine.rng.draws;auto [mid,a,b]=engine.step(sink);Phase p{engine.time,start,mid,engine.rng.draws,a,b};phases.push_back(p);flush();return p;}catch(...){failed=true;throw;}}
 void finish(){valid();ck(engine.time==engine.x.duration,"cannot finish before scenario end");if(finished)return;try{flush();if(sink.enabled){sink.out.close();ck(bool(sink.out),"trace close failed");sink.enabled=false;}finished=true;}catch(...){failed=true;throw;}}
};
struct SiteRow {S site,eco; int row,col,n; float water,snow,lai,par,surface,depth,frozen; double litter,woody,litter_k,woody_k,respiration;};
struct CohortRow {S site,sp; int row,col,index,age,layer,cold; float biomass,fol,nsc,bmax;};
inline std::vector<SiteRow> site_rows(const Session& s){s.valid();std::vector<SiteRow> result;for(auto p:s.engine.x.plan){auto q=pnet69::coord(p.site);auto& z=s.engine.sites.at(p.site);result.push_back({p.site,p.eco,q.first,q.second,int(z.cohorts.size()),z.water,z.snow,z.lai,z.par,z.surface,z.depth,z.frozen,z.pools.litter.mass,z.pools.woody.mass,z.pools.litter.decay,z.pools.woody.decay,z.pools.respiration});}return result;}
inline std::vector<CohortRow> cohort_rows(const Session& s){s.valid();std::vector<CohortRow> result;for(auto p:s.engine.x.plan){auto q=pnet69::coord(p.site);auto& z=s.engine.sites.at(p.site);for(size_t i=0;i<z.cohorts.size();++i){auto& c=z.cohorts[i];result.push_back({p.site,c.sp(),q.first,q.second,int(i+1),c.z.age,c.layer,c.cold_kill,c.z.bio,c.z.fol,c.z.nsc,c.z.bmax});}}return result;}
}
