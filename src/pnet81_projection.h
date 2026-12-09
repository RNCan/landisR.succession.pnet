#pragma once
#include "pnet80_checkpoint.h"
#include <cfenv>
#include <exception>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace pnet81 {
using namespace pnet79;
// Cohort.Biomass (PnET 4.0.1): rounded aboveground wood + truncated foliage.
inline int aboveground(float bio,float fol,float fracbelowg){
 ck(std::isfinite(bio)&&std::isfinite(fol)&&std::isfinite(fracbelowg)&&bio>=0&&fol>=0&&fracbelowg>=0&&fracbelowg<=1,"invalid biomass projection");
 ck(std::fegetround()==FE_TONEAREST,"PnET projection needs round-to-nearest");
 double ans=std::nearbyint(double((1.f-fracbelowg)*bio))+std::trunc(double(fol));
 ck(ans>=0&&ans<=std::numeric_limits<int>::max(),"aboveground biomass outside integer range");return int(ans);
}
struct Row{int row,col,age,biomass;S sp;};
inline void append_site(const Session& s,const S& at,std::pair<int,int> q,std::vector<Row>& out){
 std::set<std::pair<S,int>> keys;
 for(const auto& c:s.engine.sites.at(at).cohorts){int b=aboveground(c.z.bio,c.z.fol,F(s.engine.x.d.species.at(c.sp()),"FracBelowG"));ck(b>0,"zero aboveground biomass cannot be represented in Core CSR");ck(keys.emplace(c.sp(),c.z.age).second,"duplicate species-age cohort cannot be represented in Core CSR");out.push_back({q.first,q.second,c.z.age,b,c.sp()});}
}
inline std::vector<Row> project(const Session& s){s.valid();std::vector<Row> out;std::set<std::pair<int,int>> sites;for(const auto& p:s.engine.x.plan){auto q=pnet69::coord(p.site);ck(sites.insert(q).second,"duplicate site in projection");append_site(s,p.site,q,out);}return out;}
// R cell IDs are 1-based, column-major. Empty selection means no rows.
inline std::vector<Row> project_cells(const Session& s,const std::vector<int>& ids){
 s.valid();std::vector<Row> out;std::set<int> seen;const auto& x=s.engine.x;
 for(int id:ids){ck(id>0&&int64_t(id)<=int64_t(x.nr)*x.nc&&seen.insert(id).second,"invalid or duplicate projection cell ID");std::pair<int,int> q{(id-1)%x.nr+1,(id-1)/x.nr+1};auto at=pnet69::loc(q);ck(s.engine.sites.count(at)==1,"inactive projection cell ID");append_site(s,at,q,out);}return out;
}
// Optional read-only projection: no R calls, mutation, or RNG in workers.
struct ProjectionTask {const LandscapeSite* site;std::pair<int,int> q;size_t offset;};
inline void validate_threads(int threads){
 ck(threads>=1&&threads<=64,"PnET projection threads must be in 1..64");
#ifndef _OPENMP
 ck(threads==1,"PnET projection: OpenMP not available in this build");
#endif
}
inline std::vector<Row> project_tasks(const Session& s,const std::vector<ProjectionTask>& tasks,size_t n,int threads){
 validate_threads(threads);std::vector<Row> out(n);std::vector<std::exception_ptr> errors(tasks.size());
 const auto& species=s.engine.x.d.species;std::map<S,float> frac;
 for(const auto& t:tasks)for(const auto& c:t.site->cohorts)if(!frac.count(c.sp()))frac.emplace(c.sp(),F(species.at(c.sp()),"FracBelowG"));
 const auto& fractions=frac;
#ifdef _OPENMP
 #pragma omp parallel for schedule(static) num_threads(threads) if(threads>1 && tasks.size()>=256)
#endif
 for(int64_t i=0;i<static_cast<int64_t>(tasks.size());++i){try{
   const auto& t=tasks[i];std::set<std::pair<S,int>> keys;size_t j=t.offset;
   for(const auto& c:t.site->cohorts){int b=aboveground(c.z.bio,c.z.fol,fractions.at(c.sp()));ck(b>0,"zero aboveground biomass cannot be represented in Core CSR");ck(keys.emplace(c.sp(),c.z.age).second,"duplicate species-age cohort cannot be represented in Core CSR");out[j++]={t.q.first,t.q.second,c.z.age,b,c.sp()};}
 }catch(...){errors[i]=std::current_exception();}}
 for(const auto& e:errors)if(e)std::rethrow_exception(e);
 return out;
}
inline std::vector<Row> project_optional(const Session& s,int threads){
 validate_threads(threads);if(s.engine.x.plan.size()<256)return project(s);
 s.valid();std::vector<ProjectionTask> tasks;tasks.reserve(s.engine.x.plan.size());std::set<std::pair<int,int>> seen;size_t n=0;
 for(const auto& p:s.engine.x.plan){auto q=pnet69::coord(p.site);ck(seen.insert(q).second,"duplicate site in projection");const auto& z=s.engine.sites.at(p.site);tasks.push_back({&z,q,n});n+=z.cohorts.size();}
 return project_tasks(s,tasks,n,threads);
}
inline std::vector<Row> project_cells_optional(const Session& s,const std::vector<int>& ids,int threads){
 validate_threads(threads);if(ids.size()<256)return project_cells(s,ids);
 s.valid();std::vector<ProjectionTask> tasks;tasks.reserve(ids.size());std::set<int> seen;const auto& x=s.engine.x;size_t n=0;
 for(int id:ids){ck(id>0&&int64_t(id)<=int64_t(x.nr)*x.nc&&seen.insert(id).second,"invalid or duplicate projection cell ID");std::pair<int,int> q{(id-1)%x.nr+1,(id-1)/x.nr+1};auto at=pnet69::loc(q);ck(s.engine.sites.count(at),"inactive projection cell ID");const auto& z=s.engine.sites.at(at);tasks.push_back({&z,q,n});n+=z.cohorts.size();}
 return project_tasks(s,tasks,n,threads);
}
}
