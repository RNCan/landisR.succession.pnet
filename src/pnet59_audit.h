#pragma once
#include "pnet02ac_season_v57.h"
#include <fstream>
#include <sstream>
#include <iomanip>
#include <map>
#include <random>
#include <cstring>
#include <iostream>
#include <set>
namespace pnet59 {
using S=std::string; using V=std::vector<S>; using P=std::map<S,S>;
inline V split(const S&s,char sep){V out;if(s.empty())return out;size_t a=0;for(;;){auto b=s.find(sep,a);out.push_back(s.substr(a,b==S::npos?b:b-a));if(b==S::npos)break;a=b+1;}return out;}
inline void ck(bool x,const S&s){if(!x)throw std::runtime_error(s);}
inline void ck(bool x,const char* s){if(!x)throw std::runtime_error(s);}
inline P parse(const S&s){P p;for(auto&x:split(s,'|')){auto j=x.find('=');ck(j!=S::npos,"payload: "+x);ck(p.emplace(x.substr(0,j),x.substr(j+1)).second,"duplicate payload key");}return p;}
inline float f(const S&s){ck(s.size()==8,"float bits: "+s);uint32_t u=std::stoul(s,nullptr,16);float x;std::memcpy(&x,&u,4);return x;}
inline double d(const S&s){ck(s.size()==16,"double bits: "+s);uint64_t u=std::stoull(s,nullptr,16);double x;std::memcpy(&x,&u,8);return x;}
template<class T,class U> inline S hx(T x){U u;std::memcpy(&u,&x,sizeof(x));std::ostringstream o;o<<std::uppercase<<std::hex<<std::setfill('0')<<std::setw(sizeof(x)*2)<<u;return o.str();}
inline S hf(float x){return hx<float,uint32_t>(x);} inline S hd(double x){return hx<double,uint64_t>(x);}
inline std::vector<float> fa(const S&s){std::vector<float> a;for(auto&x:split(s,';'))a.push_back(f(x));return a;}
inline S join(const std::vector<float>&a){S s;for(float x:a){if(!s.empty())s+=';';s+=hf(x);}return s;}
inline S joini(const std::vector<int>&a){S s;for(int x:a){if(!s.empty())s+=';';s+=std::to_string(x);}return s;}
struct Row{int year,month;S grow,site,phase,event,key,payload;};
inline std::vector<Row> load(const S&file){std::ifstream in(file);ck(bool(in),"bank absent");S line;std::getline(in,line);if(!line.empty()&&line.back()=='\r')line.pop_back();ck(line=="grow\tsite\tyear\tmonth\tphase\tevent\tkey\tpayload","header");std::vector<Row>b;while(std::getline(in,line)){if(!line.empty()&&line.back()=='\r')line.pop_back();auto a=split(line,'\t');ck(a.size()==8,"columns");b.push_back({std::stoi(a[2]),std::stoi(a[3]),a[0],a[1],a[4],a[5],a[6],a[7]});}return b;}
struct Report{std::ofstream out;std::map<S,std::pair<int,int>> counts;Report(const S&p):out(p){ck(bool(out),"report absent");out<<"group\tkey\tpred\tref\texact\n";}void cmp(S g,S key,S p,S r){bool ok=p==r;auto &c=counts[g];c.first+=ok;c.second++;if(!ok)out<<g<<'\t'<<key<<'\t'<<p<<'\t'<<r<<'\t'<<(ok?1:0)<<'\n';}void eq(S g,S key,int p,int r){cmp(g,key,std::to_string(p),std::to_string(r));}};
struct RNG{std::mt19937 mt;uint64_t offset;RNG(uint32_t seed,uint64_t off):mt(seed),offset(off){mt.discard(off);}double u(){++offset;return double(mt()>>1)/2147483648.0;} double scaled(double lo,double hi){return lo+(hi-lo)*u();}};
inline std::vector<const Row*> ev(const std::vector<Row>&b,const S&e,int y=0,int m=0){std::vector<const Row*> a;for(auto&r:b)if(r.event==e&&(!y||r.year==y)&&(!m||r.month==m))a.push_back(&r);return a;}
inline const Row& one(const std::vector<Row>&b,const S&e,int y,int m){auto a=ev(b,e,y,m);ck(a.size()==1,"one: "+e);return *a[0];}
inline std::map<S,std::pair<int,int>> audit(const S&bank,const S&report){auto b=load(bank);ck(b.size()==13200,"bank count");Report r(report);auto rr=ev(b,"RNG");ck(rr.size()==1330,"RNG count");RNG rng(546798046,474200);size_t k=0;
 auto draw=[&](double lo,double hi,const S&phase,int y,int m){ck(k<rr.size(),"RNG exhausted");auto&a=*rr[k];auto p=parse(a.payload);S tag=a.key;r.eq("rng_id",tag,std::stoi(a.key),237101+int(k));r.cmp("rng_phase",tag,phase,a.phase);r.eq("rng_year",tag,y,a.year);r.eq("rng_month",tag,m,a.month);r.cmp("rng_kind",tag,"discrete",p.at("kind"));r.cmp("rng_min",tag,hd(lo),p.at("min"));r.cmp("rng_max",tag,hd(hi),p.at("max"));double x=rng.scaled(lo,hi+1),z=rng.scaled(lo,hi+1);r.cmp("rng_discarded",tag,hd(x),p.at("discarded"));r.cmp("rng_used",tag,hd(z),p.at("used"));int v=pnet56::discrete(z,int(lo),int(hi));r.eq("rng_return",tag,v,std::stoi(p.at("result")));++k;return v;};
 auto starts=ev(b,"COHORT_GROW_START");ck(starts.size()==2,"cohorts");std::vector<P> cs;std::vector<double> keys;std::vector<int> co;auto kr=ev(b,"CANOPY_KEY");ck(kr.size()==10,"keys");for(int c=0;c<2;c++){ck(starts[c]->key==std::to_string(c),"cohort index");cs.push_back(parse(starts[c]->payload));for(int i=1;i<=5;i++){double q=pnet56::key(f(cs[c].at("biomass")),i,5);ck(std::find(keys.begin(),keys.end(),q)==keys.end(),"unexpected collision");auto p=parse(kr[keys.size()]->payload);r.cmp("canopy_key",std::to_string(keys.size()),hd(q),p.at("key"));r.eq("canopy_key_cohort",std::to_string(keys.size()),c,std::stoi(kr[keys.size()]->key));r.eq("canopy_key_sub",std::to_string(keys.size()),i,std::stoi(p.at("sub")));keys.push_back(q);co.push_back(c);}}
 std::vector<int> ix{0,1,2,3,4,5,6,7,8,9};std::sort(ix.begin(),ix.end(),[&](int a,int b){return keys[a]<keys[b];});std::vector<double> sk;std::vector<int> sc;auto sr=ev(b,"CANOPY_SORTED");ck(sr.size()==10,"sorted rows");for(int i:ix){auto p=parse(sr[sk.size()]->payload);r.cmp("canopy_sorted",std::to_string(sk.size()),hd(keys[i]),p.at("key"));r.eq("canopy_sorted_cohort",std::to_string(sk.size()),co[i],std::stoi(p.at("cohort")));sk.push_back(keys[i]);sc.push_back(co[i]);}
 auto raw=pnet56::rawbins(sk,5,8000,2);auto rawr=ev(b,"RAW_BIN");ck(raw.size()==rawr.size(),"raw bins");for(size_t j=0;j<raw.size();j++)r.cmp("raw_bins",std::to_string(j),joini(raw[j]),rawr[j]->payload);
 // Same species but different ages: independent groups. Winner by max biomass contribution, last tie.
 std::vector<int> win(2,0);for(int c=0;c<2;c++){double best=-1;for(size_t j=0;j<raw.size();j++){double s=0;for(int i:raw[j])if(sc[i]==c)s+=std::nearbyint(double(f(cs[c].at("biomass"))))/5; if(s>=best){best=s;win[c]=int(j);}}}
 auto uq=win;std::sort(uq.begin(),uq.end());uq.erase(std::unique(uq.begin(),uq.end()),uq.end());std::vector<int> layers;for(int c=0;c<2;c++)layers.push_back(std::max(int(std::find(uq.begin(),uq.end(),win[c])-uq.begin()),std::stoi(cs[c].at("layer"))));std::vector<std::vector<int>> final(1+*std::max_element(layers.begin(),layers.end()));for(int i=0;i<10;i++)final[layers[sc[i]]].push_back(i);auto fr=ev(b,"FINAL_BIN");auto randref=ev(b,"RANDOM_BIN");ck(fr.size()==final.size()&&randref.size()==final.size(),"final bins");std::vector<std::vector<int>> random;for(size_t j=0;j<final.size();j++){r.cmp("final_bins",std::to_string(j),joini(final[j]),fr[j]->payload);auto bin=final[j];std::vector<int> v;while(!bin.empty()){int n=draw(0,bin.size()-1,"GROW_SETUP",1721,1);v.push_back(bin[n]);bin.erase(bin.begin()+n);}r.cmp("random_bins",std::to_string(j),joini(v),randref[j]->payload);random.push_back(v);}
 std::vector<int> order,bins;for(int j=int(random.size())-1;j>=0;j--)for(int i:random[j]){order.push_back(i);bins.push_back(j);}ck(order.size()==10,"plan size");
 // Seasonal state is predicted conditionally from observed monthly FRad and phenology.
 std::vector<pnet57::Season> season(2);std::vector<bool> first(2);for(int c=0;c<2;c++){auto&p=cs[c];season[c].init(5,f(p.at("adjFracFol")),f(p.at("lastFRad")),f(p.at("species.FracFol")),f(p.at("species.MaxFracFol")),f(p.at("species.FracFolShape")),fa(p.at("lastSeasonFRad")));first[c]=p.at("firstYear")=="1";}
 P prev;std::vector<P> annual(2);for(int y=1721;y<=1730;y++)for(int m=1;m<=12;m++){S tag=std::to_string(y)+"/"+std::to_string(m);auto ini=parse(one(b,"MONTH_INITIAL",y,m).payload);auto fin=parse(one(b,"MONTH_FINAL",y,m).payload);if(!prev.empty())for(S field:{"water","snow","lai","surface","frozen_depth","frozen_water"})r.cmp("hydro_continuity_observed",tag+"/"+field,prev.at(field),ini.at(field));prev=fin;
 auto hp=parse(one(b,"HYDRO_MONTH_START",y,m).payload);int n=std::stoi(hp.at("num_events"));std::vector<int> rain,counts(10);for(int i=0;i<n;i++){int v=draw(1,10,"PRECIPITATION",y,m);rain.push_back(v);counts[v-1]++;}auto ra=split(one(b,"RAIN_ASSIGNMENT",y,m).payload,';');ck(rain.size()==ra.size(),"rain assignment count");for(size_t j=0;j<rain.size();j++)r.eq("rain_assignment",tag+"/"+std::to_string(j+1),rain[j],std::stoi(ra[j]));
 auto vb=ev(b,"VISIT_BEFORE",y,m);auto mc=ev(b,"MONTH_COHORT",y,m);ck(vb.size()==10&&mc.size()==2,"month structure");int sub[2]={0,0};for(int j=0;j<10;j++){auto p=parse(vb[j]->payload);int c=sc[order[j]];S loc=tag+"/"+std::to_string(j+1);r.eq("visit_rank",loc,order[j],std::stoi(p.at("rank")));r.eq("visit_bin",loc,bins[j],std::stoi(p.at("bin")));r.eq("visit_cohort",loc,c,std::stoi(p.at("cohort")));r.eq("visit_index",loc,sub[c],std::stoi(p.at("index")));r.eq("rain_count",loc,counts[j],std::stoi(p.at("rain_count")));if(m==1&&y>1721&&sub[c]==0)for(S field:{"age","biomass","biomassmax","fol","nsc","adjFracFol","lastFRad","lastSeasonFRad","firstYear"})r.cmp("annual_continuity_observed",loc+"/"+field,annual[c].at(field),p.at(field));if(y>1721)r.cmp("allocation_carried_visit",loc,hf(season[c].adj),p.at("adjFracFol"));sub[c]++;r.cmp("season_history_visit_conditional",loc,join(season[c].history),p.at("lastSeasonFRad"));}
 for(int c=0;c<2;c++){ck(mc[c]->key==std::to_string(c),"month cohort key");auto p=parse(mc[c]->payload);auto fa0=fa(p.at("FRad"));ck(fa0.size()==5,"FRad count");auto &s=season[c]; // initial first-year fraction can be set by first foliage allocation; conditional until December
 float adj=y==1721?f(p.at("adjFracFol")):s.adj;
 if(y>1721)r.cmp("allocation_carried_month",tag+"/"+std::to_string(c),hf(adj),p.at("adjFracFol"));
 for(int j=0;j<5;j++){s.visit(j,fa0[j],adj);}
 s.month(p.at("leaf_on")=="1");S loc=tag+"/"+std::to_string(c);r.cmp("last_frad_conditional",loc,hf(s.last),p.at("lastFRad"));r.cmp("season_history_conditional",loc,join(s.history),p.at("lastSeasonFRad"));}
 if(m==12){auto a=ev(b,"ALLOCATION_BEFORE",y,m),z=ev(b,"ALLOCATION_AFTER",y,m);ck(a.size()==2&&z.size()==2,"annual allocation");for(int c=0;c<2;c++){auto p=parse(a[c]->payload);annual[c]=parse(z[c]->payload);auto &s=season[c];S loc=tag+"/"+std::to_string(c);r.cmp("annual_history_conditional",loc,join(s.history),p.at("lastSeasonFRad"));bool fy=first[c];s.december(fy);first[c]=fy;r.cmp("annual_allocation_conditional",loc,hf(s.adj),annual[c].at("adjFracFol"));r.cmp("annual_firstyear_conditional",loc,fy?"1":"0",annual[c].at("firstYear"));r.cmp("annual_reset_conditional",loc,join(s.history),annual[c].at("lastSeasonFRad"));}}
 }
 r.eq("rng_total","Grow",k,rr.size());r.eq("rng_offset_final","Grow",rng.offset,476860);return r.counts;
}
}
