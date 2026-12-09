#pragma once
#include "pnet77_inputs.h"
#include <numeric>
namespace pnet78 {
using namespace pnet77;
class Sites105 {
 const std::vector<Plan>& plan_; int nr_,nc_;
 std::vector<LandscapeSite> values_;
 std::vector<uint32_t> order_,dense_;
 static constexpr uint32_t missing=std::numeric_limits<uint32_t>::max();
 public:
 Sites105(const std::vector<Plan>& p,int nr,int nc):plan_(p),nr_(nr),nc_(nc){
  ck(p.size()<missing && nr>0 && nc>0,"site index dimensions");
  order_.resize(p.size());std::iota(order_.begin(),order_.end(),uint32_t(0));
  std::sort(order_.begin(),order_.end(),[&](auto a,auto b){return p[a].site<p[b].site;});
  for(size_t i=1;i<order_.size();++i)ck(p[order_[i-1]].site!=p[order_[i]].site,"duplicate plan site");
  uint64_t area=uint64_t(nr)*uint64_t(nc);
  if(area<=4ull*p.size() && area<=16000000ull)dense_.assign(size_t(area),missing);
  for(size_t i=0;i<p.size();++i){auto q=pnet69::coord(p[i].site);ck(q.first>0&&q.first<=nr&&q.second>0&&q.second<=nc&&pnet69::loc(q)==p[i].site,"invalid plan coordinate");if(!dense_.empty())dense_[size_t(q.first-1)*nc_+q.second-1]=uint32_t(i);}
  values_.resize(p.size());
 }
 size_t size()const{return values_.size();}
 const auto& order()const{return order_;}
 const S& key(size_t i)const{return plan_.at(i).site;}
 LandscapeSite& by_index(size_t i){return values_.at(i);}
 const LandscapeSite& by_index(size_t i)const{return values_.at(i);}
 uint32_t index(const S& key)const{auto it=std::lower_bound(order_.begin(),order_.end(),key,[&](uint32_t i,const S& s){return plan_[i].site<s;});return it!=order_.end()&&plan_[*it].site==key?*it:missing;}
 uint32_t index(pnet69::Coord q)const{if(q.first<=0||q.first>nr_||q.second<=0||q.second>nc_)return missing;if(!dense_.empty())return dense_[size_t(q.first-1)*nc_+q.second-1];return index(pnet69::loc(q));}
 size_t count(const S& key)const{return index(key)!=missing;}
 size_t count(pnet69::Coord q)const{return index(q)!=missing;}
 LandscapeSite& at(const S& key){return by_index(index(key));}
 const LandscapeSite& at(const S& key)const{return by_index(index(key));}
 LandscapeSite& at(pnet69::Coord q){return by_index(index(q));}
 const LandscapeSite& at(pnet69::Coord q)const{return by_index(index(q));}
 bool dense()const{return !dense_.empty();}
 size_t index_bytes()const{return (order_.capacity()+dense_.capacity())*sizeof(uint32_t);}
};
}
