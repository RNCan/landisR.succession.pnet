#pragma once
#include "pnet77_inputs.h"
#include "pnet105_sites.h"
#include <array>
#include <cstring>
namespace pnet78 {
using namespace pnet77;
inline S payload(const P& p){S z;for(auto v:p){if(!z.empty())z+='|';z+=v.first+"="+v.second;}return z;}
inline P cohort(const C& c){auto& z=c.z;return {{"species",c.sp()},{"age",std::to_string(z.age)},{"layer",std::to_string(c.layer)},{"coldKill",std::to_string(c.cold_kill)},{"leaf_on",std::to_string(z.leaf)},{"firstAlloc",std::to_string(z.fa)},{"firstDefol",std::to_string(z.fd)},{"firstYear",std::to_string(z.fy)},{"biomass",hf(z.bio)},{"biomassmax",hf(z.bmax)},{"fol",hf(z.fol)},{"nsc",hf(z.nsc)},{"lastWoodySenescence",hf(z.ws)},{"lastFoliageSenescence",hf(z.fs)},{"adjFracFol",hf(z.season.adj)},{"lastFRad",hf(z.season.last)},{"lastSeasonFRad",join(z.season.history)}};}
struct Sink {std::ofstream out;bool enabled=false;explicit Sink(S file){if(file.empty())return;out.open(file);ck(bool(out),"output");enabled=true;out<<"time\tevent\ttarget\tspecies\tother\tvalue\tdetail\n";}
 void event(int t,S type,S at,S sp,S other,S val,S detail){if(!enabled)return;out<<t<<'\t'<<type<<'\t'<<at<<'\t'<<sp<<'\t'<<other<<'\t'<<val<<'\t'<<detail<<'\n';}
 void snapshot(int t,S type,S at,S other,const LandscapeSite& x,uint64_t pairs){if(!enabled)return;P p={{"water",hf(x.water)},{"snow",hf(x.snow)},{"lai",hf(x.lai)},{"par",hf(x.par)},{"surface",hf(x.surface)},{"frozen_depth",hf(x.depth)},{"frozen_water",hf(x.frozen)},{"litter",hf(float(x.pools.litter.mass))},{"woody",hf(float(x.pools.woody.mass))},{"n",std::to_string(x.cohorts.size())}};event(t,type,at,"",other,std::to_string(pairs),payload(p));for(size_t i=0;i<x.cohorts.size();i++)event(t,"P71_COHORT",at,x.cohorts[i].sp(),type.substr(4),std::to_string(i),payload(cohort(x.cohorts[i])));}
};
// .NET historical introsort: equal distances are not stable. Unsupported heap fallback fails explicitly.
inline void sort_neighbors(std::vector<pnet69::Neighbor>& a,int lo,int hi,int depth){auto less=[](auto x,auto y){return x.distance<y.distance;};auto sw=[&](int i,int j){if(less(a[j],a[i]))std::swap(a[i],a[j]);};while(hi>lo){int n=hi-lo+1;if(n<=16){if(n==2){sw(lo,hi);return;}if(n==3){sw(lo,hi-1);sw(lo,hi);sw(hi-1,hi);return;}for(int i=lo+1;i<=hi;i++){auto x=a[i];int j=i-1;while(j>=lo&&less(x,a[j])){a[j+1]=a[j];--j;}a[j+1]=x;}return;}ck(depth-->0,"Ward sort depth outside qualified scope");int mid=lo+(hi-lo)/2;sw(lo,mid);sw(lo,hi);sw(mid,hi);auto pivot=a[mid];std::swap(a[mid],a[hi-1]);int i=lo,j=hi-1;while(true){while(less(a[++i],pivot)){}while(less(pivot,a[--j])){}if(i>=j)break;std::swap(a[i],a[j]);}std::swap(a[i],a[hi-1]);sort_neighbors(a,i+1,hi,depth);hi=i-1;}}
inline std::vector<pnet69::Neighbor> neighbors(const Inputs& x){int max=0;for(auto sp:x.ward)max=std::max(max,sp.max);double rad=max+x.cell/2.;int n=int(rad/x.cell);std::vector<pnet69::Neighbor> a;for(int r=1;r<=n+1;r++)for(int c=0;c<=n+1;c++){double rr=r*x.cell,cc=c*x.cell,d=std::sqrt(rr*rr+cc*cc);if(d<=rad)a.push_back({r,c,d});}int depth=0;for(size_t m=a.size();m;m/=2)++depth;sort_neighbors(a,0,int(a.size())-1,2*depth);return a;}
// Derived, phase-local cache: not serialized; exact F() conversion of authoritative input.
struct GrowthParams {
 float AmaxA;
 float AmaxB;
 float BFolResp;
 float CFracBiomass;
 float CO2AMaxBEff;
 float CO2HalfSatEff;
 float ColdTol;
 float DNSC;
 float DVPD1;
 float DVPD2;
 float EstMoist;
 float EstRad;
 float FolLignin;
 float FolN;
 float FolNShape;
 float FrActWd;
 float FracBelowG;
 float H1;
 float H2;
 float H3;
 float H4;
 float HalfSat;
 float InitBiomass;
 float K;
 float KWdLit;
 float LeafOnMinT;
 float Longevity;
 float MaintResp;
 float MaxFolN;
 float MaxPest;
 float O3GrowthSens;
 float PsnAgeRed;
 float PsnTMax;
 float PsnTMin;
 float PsnTOpt;
 float Q10;
 float SLWDel;
 float SLWmax;
 float TOfol;
 float TOroot;
 float TOwood;
 size_t index=0;
};
inline std::map<S,GrowthParams> growth_params(const Data& d){std::map<S,GrowthParams> out;for(const auto& a:d.species)out.emplace(a.first,GrowthParams{F(a.second,"AmaxA"),F(a.second,"AmaxB"),F(a.second,"BFolResp"),F(a.second,"CFracBiomass"),F(a.second,"CO2AMaxBEff"),F(a.second,"CO2HalfSatEff"),F(a.second,"ColdTol"),F(a.second,"DNSC"),F(a.second,"DVPD1"),F(a.second,"DVPD2"),F(a.second,"EstMoist"),F(a.second,"EstRad"),F(a.second,"FolLignin"),F(a.second,"FolN"),F(a.second,"FolNShape"),F(a.second,"FrActWd"),F(a.second,"FracBelowG"),F(a.second,"H1"),F(a.second,"H2"),F(a.second,"H3"),F(a.second,"H4"),F(a.second,"HalfSat"),F(a.second,"InitBiomass"),F(a.second,"K"),F(a.second,"KWdLit"),F(a.second,"LeafOnMinT"),F(a.second,"Longevity"),F(a.second,"MaintResp"),F(a.second,"MaxFolN"),F(a.second,"MaxPest"),F(a.second,"O3GrowthSens"),F(a.second,"PsnAgeRed"),F(a.second,"PsnTMax"),F(a.second,"PsnTMin"),F(a.second,"PsnTOpt"),F(a.second,"Q10"),F(a.second,"SLWDel"),F(a.second,"SLWmax"),F(a.second,"TOfol"),F(a.second,"TOroot"),F(a.second,"TOwood"),out.size()});return out;}
// Phase-local deterministic memoization. Referenced maps are immutable
// during build/step. Never retained across dynamic parameter/climate edits.
struct TemperatureCache {
 // Immutable pressure tables, scoped to build/step. Only identical soil parameters share.
 std::map<std::array<uint32_t,3>,std::shared_ptr<const pnet401::PressureTable50>> pressures;
 std::shared_ptr<const pnet401::PressureTable50> pressure(float a,float b,float por){
   static_assert(sizeof(float)==sizeof(uint32_t),"float key size");
   std::array<uint32_t,3> key{};std::memcpy(&key[0],&a,4);std::memcpy(&key[1],&b,4);std::memcpy(&key[2],&por,4);
   auto it=pressures.find(key);if(it!=pressures.end())return it->second;
   return pressures.emplace(key,std::make_shared<const pnet401::PressureTable50>(a,b,por)).first->second;
 }
 // Exact lookup over existing pressure bins, plus the out-of-range zero.
 // Phase-local; no changes to pressure rounding or the RNG.
 struct WaterResponse {float normal,dry,est;};
 using WaterRow=std::vector<WaterResponse>;
 std::map<const pnet401::PressureTable50*,std::vector<WaterRow>> water_rows;
 std::vector<WaterRow>& water_table(const pnet401::PressureTable50& soil,size_t n){
   auto& rows=water_rows[&soil];if(rows.empty())rows.resize(n);return rows;
 }
 static const WaterRow& water_row(std::vector<WaterRow>& rows,const pnet401::PressureTable50& soil,const GrowthParams& s){
   auto& r=rows.at(s.index);
   if(r.empty()&&std::isfinite(s.H1)&&std::isfinite(s.H2)&&std::isfinite(s.H3)&&std::isfinite(s.H4)){
     r.reserve(soil.table.size()+1);
     const double scale=1./std::pow(double(s.EstMoist),2.);
     auto add=[&](float ph){float dry=pnet401::fwater(-1.f,-1.f,s.H3,s.H4,ph);r.push_back({pnet401::fwater(s.H1,s.H2,s.H3,s.H4,ph),dry,static_cast<float>(std::min(1.,std::pow(double(dry),2.)*scale))});};
     for(float ph:soil.table){add(ph);}
     add(0.f);
   }return r;
 }
 static size_t water_index(const pnet401::PressureTable50& soil,float water){
   if(!std::isfinite(water)||water<0)throw std::invalid_argument("invalid water");
   double i=std::nearbyint(static_cast<double>(water)*100.);
   return i>=static_cast<double>(soil.table.size())?soil.table.size():static_cast<size_t>(i);
 }
 static float water_value(const WaterRow& r,const pnet401::PressureTable50& soil,size_t i,const GrowthParams& s,bool dry){
   if(!r.empty())return dry?r[i].dry:r[i].normal;
   return pnet401::fwater(dry?-1.f:s.H1,dry?-1.f:s.H2,s.H3,s.H4,i<soil.table.size()?soil.table[i]:0.f);
 }
 struct Out {pnet02ac_v54::TemperatureOutput thermal; pnet02ac_v53::ClimateDrivers drivers;};
 // One-entry memo of the exact dry-water response per species/calendar month.
 // Derived only, discarded at the end of build/step. No extra binning.
 struct Chain {float jco2=0,jh2o=0,ftempnet=0,ftempresp=0;uint32_t key=0;bool ready=false;};
 struct Slot {Out value{};bool ready=false;Chain chain;};
#ifdef PNET_CHAIN_STATS
 inline static uint64_t hits=0,misses=0,fallback=0;
#endif
 struct EstDriver {size_t index;float half,h3,h4;double rad_scale,water_scale;};
 struct Calendar {std::vector<float> pet_slope;std::vector<pnet401::SnowClimate401> snow_climate;std::vector<const std::vector<float>*> months;std::vector<std::vector<EstDriver>> est;std::vector<pnet401::Climate51> thermal;std::vector<pnet401::ThermalClimate51> thermal_stats; pnet76::Extreme extreme;std::vector<std::vector<Slot>> by_species;};
 std::map<std::tuple<S,int,int,bool>,Calendar> calendars;
 Calendar& calendar(const Data& d,const S& eco,int y0,int y1,bool after_spinup,const std::map<S,GrowthParams>& params){
   auto key=std::make_tuple(eco,y0,y1,after_spinup);auto it=calendars.find(key);if(it!=calendars.end())return it->second;
   Calendar out;std::vector<float> temps;const bool thermal_on=d.eco.at(eco)[9]==1;
   for(int yy=y0;yy<=y1;++yy)for(int mm=1;mm<=12;++mm){const auto& cl=d.climate.at({eco,std::to_string(yy)+";"+std::to_string(mm)});out.months.push_back(&cl);out.snow_climate.push_back(pnet401::snow_climate_401(cl[2],cl[6],mm,d.eco.at(eco)[6]));out.pet_slope.push_back(pnet401::pet_slope_401(cl[7]));temps.push_back(cl[2]);if(after_spinup){std::vector<EstDriver> es;for(size_t i=0;i<d.species_order.size();++i){const auto& s=params.at(d.species_order[i]);if(cl[0]>s.PsnTMin&&cl[1]<s.PsnTMax){float intercept=s.HalfSat-350.f*s.CO2HalfSatEff;float half=s.CO2HalfSatEff*cl[4]+intercept;es.push_back({i,half,s.H3,s.H4,1./std::pow(double(s.EstRad),2.),1./std::pow(double(s.EstMoist),2.)});}}out.est.push_back(std::move(es));}if(thermal_on)out.thermal.push_back({cl[2],cl[6],cl[8],mm});}
   if(thermal_on){for(size_t i=0;i<out.thermal.size();++i)out.thermal_stats.push_back(pnet401::thermal_climate51(out.thermal,i));}
   out.extreme=pnet76::extreme(temps,d.eco.at(eco)[8],after_spinup);out.by_species.resize(d.species.size());return calendars.emplace(std::move(key),std::move(out)).first->second;
 }
 static Out compute(const std::vector<float>& cl,const GrowthParams& s){
   pnet02ac_v54::TemperatureInput ti{cl[0],cl[7],cl[2],cl[9],cl[10],s.PsnTMin,s.PsnTOpt,s.PsnTMax,s.Q10,s.BFolResp,s.MaintResp,cl[11]==1,cl[12]==1};
   pnet02ac_v53::Input dx{};dx.co2=cl[4];dx.tmin=cl[0];dx.tday=cl[7];dx.halfsat=s.HalfSat;dx.co2halfsateff=s.CO2HalfSatEff;dx.dvpd1=s.DVPD1;dx.dvpd2=s.DVPD2;dx.amaxb=s.AmaxB;dx.co2amaxbeff=s.CO2AMaxBEff;
   return {pnet02ac_v54::temperature(ti),pnet02ac_v53::climate_drivers(dx)};
 }
 // Allocate lazily for encountered species; evaluation remains in original order.
 static std::vector<Slot>& row(Calendar& cal,const GrowthParams& s){auto& r=cal.by_species.at(s.index);if(r.empty())r.resize(cal.months.size());return r;}
 static const Out& get(std::vector<Slot>& r,size_t month,const std::vector<float>& cl,const GrowthParams& s){auto& slot=r[month];if(!slot.ready){slot.value=compute(cl,s);slot.ready=true;}return slot.value;}

};
inline void grow(const Data& d,const std::map<S,GrowthParams>& params,TemperatureCache& temperatures,const S& at,int time,int y0,int y1,landis_rng::Stream& rng,Last& last,uint64_t& pairs,LandscapeSite* carry,Sink& sink,const S& eco_name){
 ck(y1>=y0,"calendar"); auto &pools=carry->pools;auto &eco=d.eco.at(eco_name);ck(eco.size()==16&&(eco[9]==0||eco[9]==1)&&eco[12]>=1&&eco[12]<=100&&eco[12]==std::floor(eco[12]),"eco scope");
 if(sink.enabled){S range=std::to_string(y0)+";1;"+std::to_string(y1)+";12;"+std::to_string((y1-y0+1)*12);
 sink.snapshot(time,"P71_GROW_BEGIN",at,range,*carry,pairs);}
 auto draw=[&](int lo,int hi,bool continuous=false){last.lo=lo;last.hi=hi;last.a=last.b=0;last.continuous=continuous;double upper=hi+(continuous?0.:1.);last.a=lo+(upper-lo)*rng.next_double();last.b=lo+(upper-lo)*rng.next_double();++pairs;return last.b;};auto discrete=[&](int lo,int hi){return pnet56::discrete(draw(lo,hi),lo,hi);};
 int nc=carry->cohorts.size(),nv=nc*5;std::vector<C> c=std::move(carry->cohorts);std::vector<float> defol;std::vector<double> keys;std::vector<int> co;defol.reserve(nc);keys.reserve(nv);co.reserve(nv);for(int ci=0;ci<nc;ci++){float df=0.f;if(time){if(!d.defol.empty()){auto f=d.defol.find({time,at,c[ci].sp()});if(f!=d.defol.end())df=f->second;}if(!d.cohort_defol.empty()){auto cf=d.cohort_defol.find({time,at,c[ci].sp(),c[ci].z.age});if(cf!=d.cohort_defol.end())df=cf->second;}df=pnet76::validate_defol(df);}defol.push_back(df);for(int i=1;i<=5;i++){double k=pnet56::key(c[ci].z.bio,i,5);int attempt=0;while(std::find(keys.begin(),keys.end(),k)!=keys.end()){ck(++attempt<10000,"key loop");k=pnet56::jitter(k,draw(0,1,true));}keys.push_back(k);co.push_back(ci);}}
 std::vector<int> ix;for(int i=0;i<nv;i++)ix.push_back(i);std::sort(ix.begin(),ix.end(),[&](int a,int b){return keys[a]<keys[b];});std::vector<double> sk;std::vector<int> sc;for(int i:ix){sk.push_back(keys[i]);sc.push_back(co[i]);}auto raw=pnet56::rawbins(sk,5,d.canopy_threshold,d.canopy_layers);auto bins=raw;
 if(raw.size()>1){std::vector<int> win(nc);for(int j=0;j<nc;j++){double best=-1;for(size_t k=0;k<raw.size();k++){double sum=0;for(int i:raw[k])if(c[sc[i]].species_name==c[j].species_name&&c[sc[i]].z.age==c[j].z.age)sum+=std::nearbyint(double(c[sc[i]].z.bio))/5.;if(sum>=best){best=sum;win[j]=k;}}ck(best>0,"empty group");}auto uq=win;std::sort(uq.begin(),uq.end());uq.erase(std::unique(uq.begin(),uq.end()),uq.end());std::vector<int> layers;for(int j=0;j<nc;j++)layers.push_back(std::max(int(std::find(uq.begin(),uq.end(),win[j])-uq.begin()),c[j].layer));int nb=std::min(*std::max_element(win.begin(),win.end())+1,nc);nb=std::max(nb,1+*std::max_element(layers.begin(),layers.end()));bins.assign(nb,{});for(int i=0;i<nv;i++)bins[layers[sc[i]]].push_back(i);}
 std::vector<std::vector<int>> perm;for(size_t k=0;k<bins.size();k++){auto bin=bins[k];std::vector<int> q;for(int i:bin)c[sc[i]].layer=std::max(c[sc[i]].layer,int(k));while(!bin.empty()){int j=discrete(0,bin.size()-1);q.push_back(bin[j]);bin.erase(bin.begin()+j);}perm.push_back(q);}std::vector<int> order;for(int k=int(perm.size())-1;k>=0;k--)for(int i:perm[k])order.push_back(sc[i]);ck(order.size()==size_t(nv),"order");
 pnet02ac_v64::Site site(carry->water,carry->surface,carry->depth,carry->frozen,0,carry->snow,carry->lai,eco[0],eco[2],eco[14],eco[15],nc,temperatures.pressure(eco[14],eco[15],eco[2]));pnet02ac_v54::Ozone ozone(nv);
 // C# resets winter on each Grow and derives previous frozen fraction from depth.
 site.frozen.last_below=site.frozen.depth/eco[0];
 const bool thermal_on=eco[9]==1;auto& calendar=temperatures.calendar(d,eco_name,y0,y1,time>0,params);const auto& climate_months=calendar.months;const auto& thermal_climate=calendar.thermal;
 float fs=0,lambda=0,ctheta=0;
 if(thermal_on){
   const auto& soil=d.soil.at(eco_name);
   ck(soil=="CLAY"||soil=="SAND","thermal soil outside qualified scope");
   double clay=soil=="CLAY"?0.55:0.04;
   double ls=(1.0-clay)*360.f+clay*80.f;
   lambda=static_cast<float>(ls);
   fs=static_cast<float>(((2.0/3.0)/(1.0+0.125f*(ls/51.51f-1.0)))+((1.0/3.0)/(1.0+(1.0-2.0*0.125f)*(ls/51.51f-1.0))));
   ctheta=static_cast<float>(1942.f*(1.0-eco[2])+4186.f*eco[2]);
 }

 auto save=[&](S type,S other,const std::vector<C>& v){if(!sink.enabled)return;LandscapeSite tmp;tmp.pools=pools;tmp.water=site.hydro.water;tmp.snow=site.snow;tmp.lai=site.canopy;tmp.par=site.par;tmp.surface=site.hydro.surface;tmp.depth=site.frozen.depth;tmp.frozen=site.frozen.pct;tmp.cohorts=v;sink.snapshot(time,type,at,other,tmp,pairs);};
 const auto& extreme=calendar.extreme;
 std::vector<pnet68::Acc> acc(d.species_order.size());std::vector<const GrowthParams*> sp;for(auto& z:c)sp.push_back(&params.at(z.sp()));
 // Age and woody biomass are stable between annual allocations. Refresh
 // immediately after allocation, before visiting the remaining processes.
 auto& water_rows=temperatures.water_table(*site.pressure,params.size());
 std::vector<const TemperatureCache::WaterRow*> water_cohorts;water_cohorts.reserve(nc);
 for(auto s:sp)water_cohorts.push_back(&TemperatureCache::water_row(water_rows,*site.pressure,*s));
 std::vector<const TemperatureCache::WaterRow*> water_est;std::vector<const GrowthParams*> est_params;
 if(time){water_est.reserve(d.species_order.size());est_params.reserve(d.species_order.size());for(const auto& name:d.species_order){auto& s=params.at(name);est_params.push_back(&s);water_est.push_back(&TemperatureCache::water_row(water_rows,*site.pressure,s));}}
 std::vector<float> active_fraction(nc),age_factor(nc);
 auto refresh=[&](int ci){const auto& z=c[ci].z;const auto& s=*sp[ci];active_fraction[ci]=pnet02ac_v35::factive(s.FrActWd,z.bio);age_factor[ci]=pnet02ac_v53::age_response(z.age,s.Longevity,s.PsnAgeRed);};
 for(int ci=0;ci<nc;++ci)refresh(ci);
 std::vector<const TemperatureCache::Out*> temp(nc);std::vector<TemperatureCache::Chain*> chains(nc);std::vector<std::vector<TemperatureCache::Slot>*> temp_rows;temp_rows.reserve(nc);for(auto s:sp)temp_rows.push_back(&TemperatureCache::row(calendar,*s));
 std::vector<int> count(nv),sub(nc);
 // Only exact repeats of the original soil-water float reuse the pressure bin.
 float last_water=-1.f;size_t last_wi=0;
 auto current_wi=[&](){float w=site.hydro.water;if(w==last_water&&w>=0.f)return last_wi;last_wi=TemperatureCache::water_index(*site.pressure,w);last_water=w;return last_wi;};
 for(int y=y0;y<=y1;y++)for(int m=1;m<=12;m++){
 const auto &cl=*climate_months[(y-y0)*12+m-1];ck(cl.size()==13&&cl[5]>=0,"climate scope");float thaw=1.f,leak=eco[7];if(thermal_on){auto therm=site.thermal(thermal_climate,static_cast<size_t>((y-y0)*12+m-1),eco[13],fs,lambda,ctheta,eco[11],eco[7],&calendar.thermal_stats[(y-y0)*12+m-1],false);thaw=therm.above;leak=therm.leak;}
 site.begin(m,cl[2],cl[6],eco[6],eco[4],eco[5],int(eco[12]),cl[3],thaw,leak,thermal_on,&calendar.snow_climate[(y-y0)*12+m-1]);ozone.begin(cl[5]/1000.f);std::fill(count.begin(),count.end(),0);std::fill(sub.begin(),sub.end(),0);if(nv>0){for(int j=0;j<int(eco[12]);j++)count[discrete(1,nv)-1]++;}
 else {
  // C# calls DiscreteUniformRandom(1,0) on a bare site; degenerate interval RNG consumption remains to qualify.
  for(int j=0;j<int(eco[12]);j++)(void)draw(1,0);
  site.hydro=pnet401::bare49b(site.hydro,site.weather.melt,site.weather.rain_available,eco[0],site.above,eco[2],eco[1],site.leak,eco[10]);
 }
 for(int ci=0;ci<nc;++ci){size_t mi=(y-y0)*12+m-1;temp[ci]=&TemperatureCache::get(*temp_rows[ci],mi,cl,*sp[ci]);chains[ci]=&(*temp_rows[ci])[mi].chain;}
 const bool extreme_month=extreme.month>=0&&extreme.month==(y-y0)*12+m-1;for(int j=0;j<nv;j++){int ci=order[j],i=sub[ci]++;auto& z=c[ci].z;auto &s=*sp[ci];float fw0=s.FrActWd,tofol=s.TOfol;if(count[j]||site.weather.melt>0.f)site.infiltrate(count[j],eco[1],eco[10],nv);const auto& tr=temp[ci]->thermal;float maint=(1.f/5.f)*std::min(z.nsc,tr.maintenance*z.bio);z.nsc-=maint;
 if(m==12&&i==4){pnet02ac_v35::Input a{};a.biomass=z.bio;a.biomassmax=z.bmax;a.foliage=z.fol;a.nsc=z.nsc;a.woody_senescence=z.ws;a.foliage_senescence=z.fs;a.fracbelowg=s.FracBelowG;a.toroot=s.TOroot;a.towood=s.TOwood;a.dnsc=s.DNSC;a.fractwd=fw0;a.tofol=tofol;a.active_before=active_fraction[ci];a.age=z.age;a.leaf_on=z.leaf;a.first_alloc=z.fa;a.first_defol=z.fd;a.first_year=z.fy;a.init_biomass=int(s.InitBiomass);a.current_time=time;auto o=pnet02ac_v35::predict(a,false);if(o.initial_biomass_test&&o.alive_before_calculated)pnet73::add_litter(pools,last.aet,o.litter,s.FolLignin);pools.woody.add(o.senescence,s.KWdLit);z.bio=o.biomass;z.bmax=o.biomassmax;z.fol=o.foliage;z.nsc=o.nsc;z.ws=o.woody_senescence;z.fs=o.foliage_senescence;z.age=o.age;z.leaf=o.leaf_on;z.fa=o.first_alloc;z.fd=o.first_defol;z.fy=o.first_year;refresh(ci);}
 float act=active_fraction[ci];bool cold=extreme_month&&extreme.temperature<s.ColdTol;if(cold)c[ci].cold_kill=pnet76::marker(cl[2],eco[8]);auto pheno=pnet02ac_v32::predict({m,i,z.leaf,cold,z.fa,z.fd,z.fy,z.fol,z.nsc,z.bio,act,tofol,cl[0],s.LeafOnMinT,z.fs});if(pheno.branch==2||pheno.branch==3)pnet73::add_litter(pools,last.aet,pheno.litter,s.FolLignin);z.fol=pheno.foliage;z.nsc=pheno.nsc;z.fs=pheno.last_foliage_senescence;z.leaf=pheno.leaf_on;z.fa=pheno.first_alloc;z.fd=pheno.first_defol;z.fy=pheno.first_year;
 if(z.leaf){auto a=pnet02ac_v31::predict({m,z.leaf,z.fa,z.fd,z.fy,z.fol,z.nsc,z.bio,act,z.season.adj,z.season.lo,s.CFracBiomass,tofol,defol[ci]});z.fol=a.foliage;z.nsc=a.nsc;z.fa=a.first_alloc;z.fd=a.first_defol;z.season.adj=a.adjfracfol;}
 size_t wi=current_wi();const auto& wr=*water_cohorts[ci];float fw=TemperatureCache::water_value(wr,*site.pressure,wi,s,!time),par=site.par,lai=site.optical(ci,i,z.fol,s.SLWmax,s.SLWDel,s.K);if(!z.leaf){if(wr.empty())(void)TemperatureCache::water_value(wr,*site.pressure,wi,s,true);if(ozone.cumulative>0){auto sens=ozone_sensitivity(d.species.at(c[ci].sp()).at("O3StomataSens"));if(sens<0||sens>2)throw std::invalid_argument("v53 ozone sensitivity");}ozone.after(j+1,0.f);site.withdraw(ci,i,0.f,false);z.nsc+=0.f;const float frad=par/(par+temp[ci]->drivers.adjhalfsat);z.season.visit(i,frad,z.season.adj);continue;}const float dry=!time?fw:TemperatureCache::water_value(wr,*site.pressure,wi,s,true);
 auto full=[&](){pnet02ac_v53::Input dx{};dx.co2=cl[4];dx.tmin=cl[0];dx.tday=cl[7];dx.tave=cl[2];dx.dayspan=cl[8];dx.daylength=cl[9];dx.halfsat=s.HalfSat;dx.co2halfsateff=s.CO2HalfSatEff;dx.longevity=s.Longevity;dx.psnagered=s.PsnAgeRed;dx.foln=s.FolN;dx.maxfoln=s.MaxFolN;dx.folnshape=s.FolNShape;dx.dvpd1=s.DVPD1;dx.dvpd2=s.DVPD2;dx.amaxa=s.AmaxA;dx.amaxb=s.AmaxB;dx.co2amaxbeff=s.CO2AMaxBEff;dx.ftemp=tr.psn;dx.ftemprespday=tr.folresp;dx.o3cum=ozone.cumulative;dx.o3month=ozone.dose;dx.o3coeff=s.O3GrowthSens;dx.lasto3=ozone.before(j+1);dx.layer=j+1;dx.layers=nv;dx.h3=s.H3;dx.h4=s.H4;dx.age=z.age;dx.sensitivity=dx.o3cum>0?ozone_sensitivity(d.species.at(c[ci].sp()).at("O3StomataSens")):-1;dx.imax=5;dx.active=z.leaf;dx.par=par;dx.fw=fw;dx.fwaterozone=dry;dx.foliage=z.fol;dx.lai=lai;return pnet02ac_v53::predict(dx,temp[ci]->drivers,age_factor[ci],false);};
 pnet02ac_v53::Output dd{};
 if(s.FolNShape==0.f&&ozone.cumulative==0.f&&ozone.dose==0.f&&std::isfinite(dry)){
   auto& cc=*chains[ci];uint32_t key;std::memcpy(&key,&dry,sizeof(key));
   if(cc.ready&&cc.key==key){
#ifdef PNET_CHAIN_STATS
     ++TemperatureCache::hits;
#endif
     dd.frad=par/(par+temp[ci]->drivers.adjhalfsat);dd.fage=age_factor[ci];dd.fozone=1.f;
     dd.jco2=cc.jco2;dd.jh2o=cc.jh2o;dd.ftempnet=cc.ftempnet;dd.ftempresp=cc.ftempresp;
   }else{
#ifdef PNET_CHAIN_STATS
     ++TemperatureCache::misses;
#endif
     dd=full();cc={dd.jco2,dd.jh2o,dd.ftempnet,dd.ftempresp,key,true};
   }
 }else{
#ifdef PNET_CHAIN_STATS
   ++TemperatureCache::fallback;
#endif
   dd=full();
 }
 ozone.after(j+1,dd.o3effect);auto flux=pnet02ac_v42::predict(z.leaf,z.fol,fw,dd.frad,dd.fage,dd.ftempnet,dd.fozone,dd.ftempresp,dd.jco2,dd.jh2o,site.capacity(),5);site.withdraw(ci,i,flux.transp,z.leaf);z.nsc+=flux.net;z.season.visit(i,dd.frad,z.season.adj);
 }
 auto evap=site.finish(cl[7],eco[3],eco[1],&calendar.pet_slope[(y-y0)*12+m-1]);if(site.above>0)last.aet.set(m,evap.aet);if(time){const size_t est_wi=current_wi();for(const auto& es:calendar.est[(y-y0)*12+m-1]){float frad=site.par/(site.par+es.half);float fw=TemperatureCache::water_value(*water_est[es.index],*site.pressure,est_wi,*est_params[es.index],true);float rad=static_cast<float>(std::min(1.,std::pow(double(frad),2.)*es.rad_scale));float water=water_est[es.index]->empty()?static_cast<float>(std::min(1.,std::pow(double(fw),2.)*es.water_scale)):(*water_est[es.index])[est_wi].est;acc[es.index].season.push_back({water,rad,std::min(1.f,rad*water)});}if(m==12)for(auto& a:acc)a.december();}
 for(auto& x:c){x.z.season.month(x.z.leaf);}
 if(m==12){pools.respiration=pools.litter.decompose()+pools.woody.decompose();for(auto& x:c)x.z.season.december(x.z.fy);if(time==0)save("P71_ANNUAL",std::to_string(y),c);}
 }
 if(time){for(size_t i=0;i<acc.size();i++){auto &x=acc[i];auto &name=d.species_order[i];auto &s=params.at(name);float w=x.count?x.water/x.count:0,rad=x.count?x.rad/x.count:0,pest=w*rad*s.MaxPest;bool yes=!d.prevent.at(name)&&pest>float(draw(0,1,true));if(sink.enabled)sink.event(time,"P71_EST",at,name,std::to_string(x.count),yes?"1":"0",join({pest,w,rad}));carry->decisions.set(i,yes);}}
 for(auto it=c.rbegin();it!=c.rend();++it){auto& z=it->z;auto& sp=params.at(it->sp());if(!(z.nsc/(pnet02ac_v35::factive(sp.FrActWd,z.bio)*(z.bio+z.fol))>0.01f))pnet73::mortality(pools,last.aet,z.bio,z.fol,sp.FracBelowG,sp.KWdLit,sp.FolLignin);}
 c.erase(std::remove_if(c.begin(),c.end(),[&](C& x){auto& z=x.z;return !(z.nsc/(pnet02ac_v35::factive(params.at(x.sp()).FrActWd,z.bio)*(z.bio+z.fol))>0.01f);}),c.end());save("P71_GROW_END","",c);if(carry){for(int k=int(carry->slots.size())-1;k>=0;k--){if(carry->slots[k]!=nullptr&&std::none_of(c.begin(),c.end(),[&](const C&z){return z.species_name==carry->slots[k];})){carry->slots[k]=nullptr;carry->free.push_back(k);}}for(auto& z:c)if(z.z.season.history.empty())std::vector<float>().swap(z.z.season.history);carry->cohorts=std::move(c);carry->water=site.hydro.water;carry->surface=site.hydro.surface;carry->depth=site.frozen.depth;carry->frozen=site.frozen.pct;carry->snow=site.snow;carry->lai=site.canopy;carry->par=site.par;}
}
struct Engine {
 Inputs x;landis_rng::Stream rng;Last last;uint64_t pairs=0;int time=-1;Sites105 sites;std::vector<pnet69::Neighbor> nb;
 // ARCH0304: transient boundary gates, not a physiological checkpoint field.
 std::set<S> explicit_serotiny_species, strict_serotiny_species;
 std::map<std::pair<S,S>,double> serotiny_arrivals;
 std::set<S> recruitment_block_cells; std::set<std::pair<S,S>> recruitment_block_species;
 bool recruitment_blocked(const S& site,const S& sp) const {
   return (!recruitment_block_cells.empty() && recruitment_block_cells.count(site)) ||
          (!recruitment_block_species.empty() && recruitment_block_species.count({site,sp}));
 }
 Engine(const Engine&)=delete;Engine& operator=(const Engine&)=delete;
 explicit Engine(Inputs inputs):x(std::move(inputs)),rng(x.seed),sites(x.plan,x.nr,x.nc),nb(neighbors(x)){ck(x.d.site_eco.size()==x.plan.size(),"site eco count");for(const auto& p:x.plan)ck(x.d.site_eco.at(p.site)==p.eco,"site eco identity");x.d.site_eco.clear();}
 void build(Sink& sink){ck(time==-1,"already built");auto params=growth_params(x.d);TemperatureCache temperatures;auto cm=communities(x.comm,x.year);std::map<std::pair<int,S>,size_t> cache;for(size_t pi=0;pi<x.plan.size();++pi){const auto& p=x.plan[pi];auto key=std::make_pair(p.community,p.eco);LandscapeSite site;bool hit=cache.count(key)&&!x.outputs.count(p.site);if(hit)site=cache_copy(x.d,sites.by_index(cache.at(key)),x.bin);else{if(!cache.count(key))cache[key]=pi;site.water=x.d.eco.at(p.eco).at(1);site.par=x.d.climate.at({p.eco,std::to_string(x.year)+";1"}).at(3);const auto& b=cm.at(p.community);size_t i=0;while(i<b.size()){int year=b[i].first;while(i<b.size()&&b[i].first==year){auto c=newborn(x.d,b[i].second);bool created=add(site,c,x.bin);if(sink.enabled)sink.event(0,"P71_SPIN_BIRTH",p.site,c.sp(),std::to_string(year),created?"1":"0",payload(cohort(c)));++i;}int end=i<b.size()?b[i].first:x.year;if(year<end)grow(x.d,params,temperatures,p.site,0,year,end-1,rng,last,pairs,&site,sink,p.eco);}}if(sink.enabled)sink.snapshot(0,"P71_INIT_END",p.site,std::to_string(p.community),site,pairs);sites.by_index(pi)=std::move(site);}time=0;}
 std::tuple<uint64_t,int,int> step(Sink& sink){ck(time>=0&&time+x.step<=x.duration,"step outside scenario");auto params=growth_params(x.d);TemperatureCache temperatures;time+=x.step;for(size_t pi=0;pi<x.plan.size();++pi){const auto& p=x.plan[pi];grow(x.d,params,temperatures,p.site,time,x.year+time-x.step,x.year+time-1,rng,last,pairs,&sites.by_index(pi),sink,p.eco);}auto mid=rng.draws;using namespace pnet69;struct WardLookup{const S* key; size_t index;};std::vector<WardLookup> lookup;lookup.reserve(x.ward.size());for(const auto& sp:x.ward)lookup.push_back({species_key(x.d,sp.name),decision_index(x.d,sp.name)});auto mature=[&](Coord at,const S* key,int age){auto& v=sites.at(at).cohorts;return std::any_of(v.begin(),v.end(),[&](const C& c){return c.species_name==key&&c.z.age>=age;});};
 // C# Ward69Snapshot is called on the first SufficientResources delegate,
 // potentially AFTER earlier sites have planted (or skipped reproduction).
 // Observational only: no changes to cohorts, RNG, or reproduction order.
 bool snapshot_written=false;auto snapshot_once=[&](){if(!sink.enabled||snapshot_written)return;snapshot_written=true;for(const auto& p:x.plan)for(size_t k=0;k<x.ward.size();++k){const auto& sp=x.ward[k];const auto& l=lookup[k];auto& s=sites.at(p.site);std::vector<int> ages;for(auto& c:s.cohorts)if(c.species_name==l.key)ages.push_back(c.z.age);sink.event(time,"SNAPSHOT",p.site,sp.name,"",S(mature(coord(p.site),l.key,sp.maturity)?"1":"0")+";"+(s.decisions.at(l.index)?"1":"0"),joini(ages));}};
 // Explicit serotiny replaces the legacy local serotiny signal for selected species only.
 if(!explicit_serotiny_species.empty()) for(auto it=x.regeneration.serotiny.begin();it!=x.regeneration.serotiny.end();){
   if(explicit_serotiny_species.count(it->second)) it=x.regeneration.serotiny.erase(it);else ++it;}
 int added=0,merged=0;for(size_t pi=0;pi<x.plan.size();++pi){const auto& p=x.plan[pi];
 bool legacy_skip=false;
 if(x.regeneration.enabled){auto& site=sites.by_index(pi);auto create=[&](const S& sp,const S& type){auto child=newborn(x.d,sp);bool created=add(site,child,x.bin);added+=created;merged+=!created;if(sink.enabled)sink.event(time,"ADD",p.site,sp,"",created?"1":"0",type);if(sink.enabled)sink.event(time,"P71_DIST_REGEN",p.site,sp,type,created?"1":"0",payload(cohort(child)));};
 bool skip=pnet88::reproduce(x.regeneration,p.site,x.d.species_order,x.d.excluded.count(p.site)>0,[&](const S& sp){snapshot_once();if(sink.enabled)sink.event(time,"RESOURCE",p.site,sp,"","1","");return !recruitment_blocked(p.site,sp);},[&](const S& sp){bool est=site.decisions.at(decision_index(x.d,sp));if(sink.enabled)sink.event(time,"ESTABLISH",p.site,sp,"",est?"1":"0","");return est;},[&](const S& sp){return !recruitment_blocked(p.site,sp) && x.d.planting.count({p.site,sp})>0;},[&](){return rng.next_double();},create);
 legacy_skip=skip;
 }
 // New scientific mode: released seeds arrive after growth and use native
 // establishment decisions. Planting wins for the same site/species.
 if(!serotiny_arrivals.empty() && !x.d.excluded.count(p.site)){
   auto& site=sites.by_index(pi);
   for(const auto& sp:x.d.species_order){auto it=serotiny_arrivals.find({p.site,sp});
     if(it==serotiny_arrivals.end()||recruitment_blocked(p.site,sp)||x.d.planting.count({p.site,sp})||!site.decisions.at(decision_index(x.d,sp)))continue;
     if(it->second>=1.0||rng.next_double()<it->second){bool created=add(site,newborn(x.d,sp),x.bin);added+=created;merged+=!created;if(sink.enabled)sink.event(time,"ADD",p.site,sp,"",created?"1":"0","serotiny.explicit");}
   }
 }
 if(legacy_skip)continue;
 const auto q=coord(p.site);auto& s=sites.by_index(pi);for(size_t k=0;k<x.ward.size();++k){const auto& sp=x.ward[k];const auto& l=lookup[k];bool est=s.decisions.at(l.index);snapshot_once();if(sink.enabled)sink.event(time,"RESOURCE",p.site,sp.name,"","1","");if(sink.enabled)sink.event(time,"ESTABLISH",p.site,sp.name,"",est?"1":"0","");auto mat=[&](Coord w){bool yes=mature(w,l.key,sp.maturity);if(sink.enabled)sink.event(time,"MATURE",p.site,sp.name,loc(w),yes?"1":"0","");return yes;};bool planted=x.d.planting.count({p.site,sp.name})>0;bool yes=false;if(!x.d.excluded.count(p.site) && !recruitment_blocked(p.site,sp.name)){
 if(planted)yes=true;
 else if(strict_serotiny_species.count(sp.name))yes=false;
 else if(x.seeding==SeedMode::NoDispersal)yes=est&&mat(q);
 else if(x.seeding==SeedMode::Universal)yes=est;
 else yes=ward(q,sp.eff,sp.max,x.cell,nb,true,est,[&](Coord w){return sites.count(w)>0;},mat,[&](){return rng.next_double();});
 }if(yes){bool created=add(s,newborn(x.d,sp.name),x.bin);added+=created;merged+=!created;if(sink.enabled)sink.event(time,"ADD",p.site,sp.name,"",created?"1":"0",planted?"plant":"seed");}}}
 if(sink.enabled){for(const auto& p:x.plan){sink.snapshot(time,"P71_POST_REPRO",p.site,"",sites.at(p.site),pairs);}}
 x.d.planting.clear();x.d.excluded.clear();x.d.cohort_defol.clear();recruitment_block_cells.clear();recruitment_block_species.clear();explicit_serotiny_species.clear();strict_serotiny_species.clear();serotiny_arrivals.clear();return {mid,added,merged};}
};
inline void simulate(S dir,S defaults,S pred,S phases,std::function<void(int,uint64_t,int)> progress={}){Engine e(read_inputs(dir,defaults));Sink sink(pred);std::ofstream f(phases);ck(bool(f),"phase file");f<<"time\tstart\treproduction\tend\tadded\tmerged\n";for(int t=e.x.step;t<=e.x.duration;t+=e.x.step)for(auto n:e.nb)sink.event(t,"NEIGHBOR","","",pnet69::loc({n.row,n.col}),hd(n.distance),"");e.build(sink);f<<"0\t0\t"<<e.rng.draws<<'\t'<<e.rng.draws<<"\t0\t0\n";if(progress)progress(0,e.rng.draws,0);while(e.time<e.x.duration){auto start=e.rng.draws;auto [mid,a,b]=e.step(sink);f<<e.time<<'\t'<<start<<'\t'<<mid<<'\t'<<e.rng.draws<<'\t'<<a<<'\t'<<b<<'\n';f.flush();if(progress)progress(e.time,e.rng.draws,a);}}
// Validation deliberately separate: the prediction file is closed before the oracle is read.
inline bool selected(S k){return k=="P71_INIT_END"||k=="P71_GROW_BEGIN"||k=="P71_GROW_END"||k=="P71_ANNUAL"||k=="P71_POST_REPRO"||k=="P71_COHORT"||k=="P71_SPIN_BIRTH"||k=="P71_EST"||k=="NEIGHBOR"||k=="SNAPSHOT"||k=="RESOURCE"||k=="ESTABLISH"||k=="MATURE"||k=="ADD";}
inline std::map<S,std::vector<V>> records(S file){std::ifstream in(file);ck(bool(in),"trace missing");S l;std::getline(in,l);std::map<S,std::vector<V>> v;while(std::getline(in,l)){if(!l.empty()&&l.back()=='\r')l.pop_back();auto a=split(l,'\t');ck(a.size()==7,"trace format");if(selected(a[1]))v[a[1]].push_back(std::move(a));}return v;}
inline std::map<S,std::pair<int,int>> compare(S pred,S bank,S report){auto a=records(pred),b=records(bank);Report r(report);ck(a.size()==b.size(),"event groups differ");for(auto& block:b){auto k=block.first;auto& x=a[k];auto& y=block.second;r.eq(k+"_coverage","all",x.size(),y.size());for(size_t i=0;i<std::min(x.size(),y.size());++i){auto& p=x[i];auto& q=y[i];S tag=std::to_string(i);for(int j=0;j<6;++j)r.cmp(k,tag+"/"+std::to_string(j),p[j],q[j]);if(k=="P71_COHORT"||k=="P71_SPIN_BIRTH"||k=="P71_INIT_END"||k=="P71_GROW_BEGIN"||k=="P71_GROW_END"||k=="P71_ANNUAL"||k=="P71_POST_REPRO"){auto pp=parse(p[6]),qq=parse(q[6]);bool isc=k=="P71_COHORT"||k=="P71_SPIN_BIRTH";ck(pp.size()==(isc?17u:10u),"predicted snapshot schema");const V fields=isc?V{"species","age","layer","coldKill","leaf_on","firstAlloc","firstDefol","firstYear","biomass","biomassmax","fol","nsc","lastWoodySenescence","lastFoliageSenescence","adjFracFol","lastFRad","lastSeasonFRad"}:V{"water","snow","lai","par","surface","frozen_depth","frozen_water","litter","woody","n"};for(auto field:fields)ck(pp.count(field)==1,"missing predicted field: "+field);for(auto field:pp)r.cmp(k,tag+"/"+field.first,field.second,qq.at(field.first));}else r.cmp(k,tag+"/detail",p[6],q[6]);}}return r.counts;}
}
