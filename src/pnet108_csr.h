#pragma once
#include "pnet104_projection.h"
#include <tuple>
// Read-only equality with the Core state CSR (zero-based species/offsets,
// one-based cell_state). Compare per-cell multisets, never change the RNG.
namespace pnet108 {
using Key=std::tuple<int,double,double>;
template<class IV,class NV>
bool csr_equal(const pnet79::Session& s,const IV& ids,const IV& cell_state,
 const IV& offset,const IV& species,const NV& age,const NV& biomass) {
 s.valid(); const auto& x=s.engine.x;
 if(ids.size()!=cell_state.size()||static_cast<size_t>(ids.size())!=x.plan.size()||offset.size()==0||species.size()!=age.size()||species.size()!=biomass.size()) return false;
 if(offset[0]!=0||offset[offset.size()-1]!=species.size())return false;
 for(size_t j=1;j<static_cast<size_t>(offset.size());++j)if(offset[j]<offset[j-1]||offset[j]>species.size())return false;
 std::map<std::string,int> codes;std::vector<float> frac;
 for(const auto& sp:x.d.species_order){codes.emplace(sp,static_cast<int>(frac.size()));frac.push_back(pnet79::F(x.d.species.at(sp),"FracBelowG"));}
 std::vector<Key> a,b;
 // Core active ids are in increasing column-major cell order. Check this,
 // so a duplicate id can never mask a missing cell.
 int previous=0;
 for(size_t i=0;i<static_cast<size_t>(ids.size());++i){
  int id=ids[i], st=cell_state[i];if(id<=previous||id<=0||int64_t(id)>int64_t(x.nr)*x.nc||st<1||st>=offset.size())return false;previous=id;
  auto q=pnet104::projection_coord(s,id); if(!s.engine.sites.count(q))return false;
  const auto& site=s.engine.sites.at(q); int lo=offset[st-1],hi=offset[st];
  if(static_cast<size_t>(hi-lo)!=site.cohorts.size())return false;
  a.clear();b.clear();
  for(const auto& c:site.cohorts){auto at=codes.find(c.sp());if(at==codes.end())return false;
   int v=pnet81::aboveground(c.z.bio,c.z.fol,frac[at->second]);if(v<=0)return false;
   a.emplace_back(at->second,c.z.age,v);}
  for(int j=lo;j<hi;++j){int sp=species[j];double ag=age[j],v=biomass[j];
   if(sp<0||static_cast<size_t>(sp)>=frac.size()||!std::isfinite(ag)||!std::isfinite(v)||v<=0)return false;
   b.emplace_back(sp,ag,v);}
  if(a!=b){std::sort(a.begin(),a.end());std::sort(b.begin(),b.end());if(a!=b)return false;}
  // The historical projection rejects duplicate species-age keys even if
  // the CSR happens to contain the same duplicates. Preserve that check.
  if(!std::is_sorted(a.begin(),a.end()))std::sort(a.begin(),a.end());
  for(size_t j=1;j<a.size();++j)if(std::get<0>(a[j-1])==std::get<0>(a[j])&&std::get<1>(a[j-1])==std::get<1>(a[j]))return false;
 }
 return true;
}
}
