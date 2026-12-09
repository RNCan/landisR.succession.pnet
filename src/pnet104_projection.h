#pragma once
#include "pnet81_projection.h"
namespace pnet104 {
// Sequential projection sink: preserve ordering and validation of the historical
// projection. Species reference is valid only while the originating session lives.
using pnet79::Session;using pnet79::S;using pnet79::ck;
inline size_t projection_size(const Session& s){s.valid();size_t n=0;for(const auto& p:s.engine.x.plan){const auto& c=s.engine.sites.at(p.site).cohorts;ck(c.size()<=std::numeric_limits<size_t>::max()-n,"projection size overflow");n+=c.size();}return n;}
inline std::pair<int,int> projection_coord(const Session& s,int id){const auto& x=s.engine.x;ck(id>0&&int64_t(id)<=int64_t(x.nr)*x.nc,"invalid projection cell ID");return {(id-1)%x.nr+1,(id-1)/x.nr+1};}
inline size_t projection_size(const Session& s,const std::vector<int>& ids){s.valid();size_t n=0;std::set<int> seen;for(int id:ids){auto q=projection_coord(s,id);ck(seen.insert(id).second,"duplicate projection cell ID");ck(s.engine.sites.count(q),"inactive projection cell ID");const auto& z=s.engine.sites.at(q);ck(z.cohorts.size()<=std::numeric_limits<size_t>::max()-n,"projection size overflow");n+=z.cohorts.size();}return n;}
template<class Sink> void visit_site(const Session& s,const S& at,std::pair<int,int> q,Sink& sink){std::set<std::pair<S,int>> keys;for(const auto& c:s.engine.sites.at(at).cohorts){int b=pnet81::aboveground(c.z.bio,c.z.fol,pnet79::F(s.engine.x.d.species.at(c.sp()),"FracBelowG"));ck(b>0,"zero aboveground biomass cannot be represented in Core CSR");ck(keys.emplace(c.sp(),c.z.age).second,"duplicate species-age cohort cannot be represented in Core CSR");sink(q.first,q.second,c.sp(),c.z.age,b);}}
template<class Sink> void visit_projection(const Session& s,Sink&& sink){s.valid();std::set<std::pair<int,int>> seen;for(const auto& p:s.engine.x.plan){auto q=pnet69::coord(p.site);ck(seen.insert(q).second,"duplicate site in projection");visit_site(s,p.site,q,sink);}}
template<class Sink> void visit_projection(const Session& s,const std::vector<int>& ids,Sink&& sink){s.valid();std::set<int> seen;for(int id:ids){auto q=projection_coord(s,id);ck(seen.insert(id).second,"duplicate projection cell ID");auto at=pnet69::loc(q);ck(s.engine.sites.count(at)==1,"inactive projection cell ID");visit_site(s,at,q,sink);}}
}
