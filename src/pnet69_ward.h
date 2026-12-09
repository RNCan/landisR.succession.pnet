#pragma once
#include "pnet_mt19937.h"
#include <landisR/ward_recruitment.hpp>
#include <algorithm>
#include <array>
#include <cstring>
#include <cmath>
#include <functional>
#include <vector>
#include <map>
#include <fstream>
#include <set>
#include <stdexcept>
namespace pnet69 {
using S=std::string; using Coord=std::pair<int,int>;
struct Neighbor {int row,col; double distance;};
inline double probability(double eff,double max,double d,double cell) {
 if (!(eff>0 && max>0 && cell>0 && d>=0)) throw std::runtime_error("Ward distances invalid");
 const double ratio=.95, a=std::log(1-ratio)/eff,b=std::log(.01)/max;
 double lo=std::max(0.,d-cell), hi=d;
 if(cell<=eff && d<=eff)return std::exp(a*lo)-std::exp(a*hi);
 if(cell>eff && d<=cell)return std::exp(a*lo)-(1-ratio)*std::exp(b*(hi-eff));
 return (1-ratio)*std::exp(b*(lo-eff))-(1-ratio)*std::exp(b*(hi-eff));
}
inline std::array<Coord,4> quadrants(int r,int c){return landis_recruitment::ward_offsets(r,c);}
// Source: Library-Succession v8.0 WardSeedDispersal.cs. Ordered neighborhood is supplied
// by installed C# oracle, not re-sorted (ties in List.Sort are not assumed stable).
// The direct Core draw convention is a hypothesis tested by callback trace.
template<class Active,class Mature,class Draw> bool ward(Coord target,int eff,int max,double cell,const std::vector<Neighbor>& nb,bool resources,bool establishment,Active active,Mature mature,Draw draw){
 if(!resources||!establishment)return false;
 if(eff==-1)return true;
 if(mature(target))return true;
 for(const auto &n:nb){if(n.distance>max+(cell/2.*1.414))return false;
  double p=probability(eff,max,n.distance,cell);
  if(landis_recruitment::visit_ward_group(quadrants(n.row,n.col),[&](){return draw();},[&](double u){return p>u;},[&](Coord q){Coord at={target.first+q.first,target.second+q.second};return active(at)&&mature(at);}))return true;
 }
 return false;
}
inline std::vector<S> split(const S&s,char c){std::vector<S> v;size_t a=0;for(size_t i=0;i<=s.size();++i)if(i==s.size()||s[i]==c){v.push_back(s.substr(a,i-a));a=i+1;}return v;}
inline Coord coord(const S&s){auto a=split(s,',');if(a.size()!=2)throw std::runtime_error("invalid coordinate "+s);return {std::stoi(a[0]),std::stoi(a[1])};}
inline S loc(Coord p){return std::to_string(p.first)+","+std::to_string(p.second);}
inline double unhex(const S&s){if(s.size()!=16)throw std::runtime_error("invalid double bits");auto u=std::stoull(s,nullptr,16);double d;std::memcpy(&d,&u,8);return d;}
struct Pair {double lo,hi,a,b;};
inline Pair pair(const S&s){auto p=split(s,';');if(p.size()!=6)throw std::runtime_error("pair schema");return {unhex(p[2]),unhex(p[3])+(p[1]=="discrete"?1.:0.),unhex(p[4]),unhex(p[5])};}
inline std::uint64_t find_pair(const Pair&p,const std::vector<double>& words){std::uint64_t found=0;int n=0;for(size_t i=0;i+1<words.size();++i){if(p.lo+(p.hi-p.lo)*words[i]==p.a && p.lo+(p.hi-p.lo)*words[i+1]==p.b){found=i;++n;}}if(n!=1)throw std::runtime_error("RNG pair matches="+std::to_string(n));return found;}
struct Event{S type,target,sp,other,value,detail;};
struct Species{S name;int maturity,eff,max;};
struct State{std::vector<int> ages;bool est=false;};
struct Result{std::uint64_t first_id=0,last_id=0;std::vector<S> focal_recruits;int time=0;std::uint64_t start=0,end=0,first=0;int expected=0,observed=0,exact=0,maturity_checks=0,maturity_exact=0,added=0,merged=0;S first_diff;};
inline S repr(const Event&e){return e.type+"|"+e.target+"|"+e.sp+"|"+e.other+"|"+e.value+"|"+e.detail;}
using Snapshot=std::map<std::pair<Coord,S>,State>;
using Before=std::function<void(const Result&,Snapshot&)>;
using After=std::function<void(const Result&)>;
inline std::uint64_t pair_id(const S& x){return std::stoull(split(x,';').at(0));}
inline void verify_pair(const S& x,std::uint64_t offset,const std::vector<double>& words){auto p=pair(x);if(offset+1>=words.size()||p.lo+(p.hi-p.lo)*words[offset]!=p.a||p.lo+(p.hi-p.lo)*words[offset+1]!=p.b)throw std::runtime_error("RNG boundary pair mismatch at "+std::to_string(offset));}
inline std::vector<Result> audit(const S&path,Before before,After after,std::uint32_t seed=546798046,std::size_t cap=7000000){
 std::ifstream in(path);if(!in)throw std::runtime_error("oracle inaccessible");S line;std::getline(in,line);if(!line.empty()&&line.back()=='\r')line.pop_back();if(line!="time\tevent\ttarget\tspecies\tother\tvalue\tdetail")throw std::runtime_error("header");
 std::map<int,std::vector<Event>> data;while(std::getline(in,line)){if(!line.empty()&&line.back()=='\r')line.pop_back();auto t=split(line,'\t');if(t.size()!=7)throw std::runtime_error("oracle schema");data[std::stoi(t[0])].push_back({t[1],t[2],t[3],t[4],t[5],t[6]});}
 if(data.size()!=5)throw std::runtime_error("five passes required");
 landis_rng::Stream rng(seed);std::vector<double> words;words.reserve(cap);for(size_t i=0;i<cap;++i)words.push_back(rng.next_double());
 std::vector<Result> out;
 for(auto &block:data){Result z;z.time=block.first;std::vector<Species> species;std::vector<Coord> sites;std::set<Coord> active;std::vector<Neighbor> nb;std::map<std::pair<Coord,S>,State> st;std::map<S,int> maturity;double cell=0;int bin=0;std::vector<Event> observed,predicted;bool start=false,first=false;S firstpair,lastpair,beginpair,endpair;
 for(auto &e:block.second){
  if(e.type=="LAST_GROW_PAIR"){lastpair=e.detail;z.last_id=pair_id(e.detail);start=true;}
  else if(e.type=="FIRST_PAIR"){firstpair=e.detail;z.first_id=pair_id(e.detail);first=true;}
  else if(e.type=="RUN_BEGIN")beginpair=e.detail;
  else if(e.type=="RUN_END")endpair=e.detail;
  else if(e.type=="CELL_LENGTH"){cell=unhex(e.value);bin=std::stoi(e.detail);}
  else if(e.type=="NEIGHBOR"){auto q=coord(e.other);nb.push_back({q.first,q.second,unhex(e.value)});}
  else if(e.type=="SPECIES"){auto x=split(e.detail,';');if(x.size()!=2)throw std::runtime_error("species distances");species.push_back({e.sp,std::stoi(e.value),std::stoi(x[0]),std::stoi(x[1])});maturity[e.sp]=std::stoi(e.value);}
  else if(e.type=="SITE"){auto q=coord(e.target);if(!active.insert(q).second)throw std::runtime_error("duplicate site");sites.push_back(q);}
  else if(e.type=="SNAPSHOT"){auto vals=split(e.value,';');if(vals.size()!=2)throw std::runtime_error("snapshot flags");State a;a.est=vals[1]=="1";if(!e.detail.empty())for(auto x:split(e.detail,';'))a.ages.push_back(std::stoi(x));bool m=std::any_of(a.ages.begin(),a.ages.end(),[&](int age){return age>=maturity.at(e.sp);});++z.maturity_checks;if(m==(vals[0]=="1"))++z.maturity_exact;if(!st.emplace(std::make_pair(coord(e.target),e.sp),a).second)throw std::runtime_error("duplicate snapshot");}
  else if(e.type=="RESOURCE"||e.type=="ESTABLISH"||e.type=="MATURE"||e.type=="ADD")observed.push_back(e);
 }
 if(!start||!first||z.first_id==0||z.last_id<z.first_id||pair_id(beginpair)+1!=z.first_id||endpair!=lastpair)throw std::runtime_error("boundary schema");
 z.first=out.empty()?2*(z.first_id-1):out.back().end;
 if(!out.empty()&&z.first_id!=out.back().last_id+1)throw std::runtime_error("wrapper ID gap");
 z.start=z.first+2*(z.last_id-z.first_id+1);
 verify_pair(firstpair,z.first,words);verify_pair(lastpair,z.start-2,words);
 if(out.empty())verify_pair(beginpair,z.first-2,words);
 if(!start||!first||z.first>=z.start||cell<=0||bin<=0||nb.empty()||species.size()!=16||sites.empty()||st.size()!=sites.size()*species.size())throw std::runtime_error("incomplete oracle");
 before(z,st);auto offset=z.start;for(auto q:sites)for(auto sp:species){auto &s=st.at({q,sp.name});S target=loc(q);predicted.push_back({"RESOURCE",target,sp.name,"","1",""});predicted.push_back({"ESTABLISH",target,sp.name,"",s.est?"1":"0",""});
 auto mature=[&](Coord w){auto &v=st.at({w,sp.name}).ages;bool m=std::any_of(v.begin(),v.end(),[&](int a){return a>=sp.maturity;});predicted.push_back({"MATURE",target,sp.name,loc(w),m?"1":"0",""});return m;};
 bool result=ward(q,sp.eff,sp.max,cell,nb,true,s.est,[&](Coord w){return active.count(w)>0;},mature,[&](){if(offset>=words.size())throw std::runtime_error("RNG limit");return words[offset++];});
 if(result){bool add=std::none_of(s.ages.begin(),s.ages.end(),[&](int age){return age<bin;});if(add){s.ages.push_back(1);++z.added;if(q==Coord(9,9))z.focal_recruits.push_back(sp.name);}else ++z.merged;predicted.push_back({"ADD",target,sp.name,"",add?"1":"0","seed"});}}
 z.end=offset;z.expected=static_cast<int>(predicted.size());z.observed=static_cast<int>(observed.size());for(size_t i=0;i<std::max(predicted.size(),observed.size());++i){S a=i<predicted.size()?repr(predicted[i]):"<absent>",b=i<observed.size()?repr(observed[i]):"<absent>";if(a==b)++z.exact;else if(z.first_diff.empty())z.first_diff="row "+std::to_string(i+1)+" predicted="+a+" observed="+b;}
 after(z);out.push_back(z);
 }return out;
}
}
