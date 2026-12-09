#pragma once
#include "pnet79_session.h"
#include <cstring>
#include <memory>
#include <type_traits>
#include <string_view>
#include <istream>
namespace pnet80 {
using namespace pnet79;
// Explicit versioned little endian fields, never object memory or pointers.
struct Writer {
 S b; const std::vector<S>* decision_species=nullptr; std::vector<size_t> decision_order;
 std::ostream* output=nullptr; uint64_t hash=14695981039346656037ull, bytes=0;
 static constexpr size_t chunk=262144;
 void flush_chunk(){if(!output||b.empty())return;for(unsigned char c:b){hash^=c;hash*=1099511628211ull;}output->write(b.data(),static_cast<std::streamsize>(b.size()));if(!*output)throw std::runtime_error("checkpoint stream write");bytes+=b.size();b.clear();}
 void append(const char* p,size_t n){if(!output){b.append(p,n);return;}while(n){size_t take=std::min(n,chunk-b.size());b.append(p,take);p+=take;n-=take;if(b.size()==chunk)flush_chunk();}}
 void u(uint64_t n,int k){
#if (defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__) || defined(_WIN32)
 append(reinterpret_cast<const char*>(&n),static_cast<size_t>(k));
#else
 char a[8];for(int i=0;i<k;++i)a[i]=char((n>>(8*i))&255);append(a,static_cast<size_t>(k));
#endif
 }
 template<class T> void operator()(T& x){if constexpr(std::is_same_v<T,bool>)u(x,1);else if constexpr(std::is_integral_v<T>)u(uint64_t(x),sizeof(T));else if constexpr(std::is_floating_point_v<T>){using U=std::conditional_t<sizeof(T)==4,uint32_t,uint64_t>;U v;std::memcpy(&v,&x,sizeof v);u(v,sizeof v);}else xio(*this,x);}
 template<class T,class... A> void operator()(T& x,A&... a){(*this)(x);((*this)(a),...);}
};
struct Reader {
 std::string_view b;size_t pos=0;int version=2; const std::vector<S>* decision_species=nullptr; std::map<S,size_t> decision_indices; const Data* species_data=nullptr;
 std::istream* input=nullptr;size_t limit=0;std::vector<char> buffer;size_t begin=0,end=0;uint64_t hash=14695981039346656037ull;
 Reader(std::string_view data,size_t offset=0,int ver=2):b(data),pos(offset),version(ver),limit(data.size()){}
 Reader(std::istream& in,size_t n):input(&in),limit(n),buffer(Writer::chunk){}
 size_t remaining()const{return limit-pos;}
 void read_bytes(char* dest,size_t n){ck(n<=remaining(),"truncated checkpoint");if(!n)return;if(!input){std::memcpy(dest,b.data()+pos,n);pos+=n;return;}
 while(n){if(begin==end){size_t take=std::min(buffer.size(),remaining());input->read(buffer.data(),static_cast<std::streamsize>(take));ck(bool(*input),"checkpoint stream read");begin=0;end=take;for(size_t i=0;i<take;++i){hash^=static_cast<unsigned char>(buffer[i]);hash*=1099511628211ull;}}size_t take=std::min(n,end-begin);std::memcpy(dest,buffer.data()+begin,take);begin+=take;pos+=take;dest+=take;n-=take;}}
 uint64_t u(int k){uint64_t v=0;
#if (defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__) || defined(_WIN32)
 read_bytes(reinterpret_cast<char*>(&v),size_t(k));
#else
 char a[8];read_bytes(a,size_t(k));for(int i=0;i<k;++i)v|=uint64_t(static_cast<unsigned char>(a[i]))<<(8*i);
#endif
 return v;}
 template<class T> void operator()(T& x){if constexpr(std::is_same_v<T,bool>){auto v=u(1);ck(v<=1,"checkpoint bool");x=bool(v);}else if constexpr(std::is_integral_v<T>){using U=std::make_unsigned_t<T>;U v=U(u(sizeof(T)));std::memcpy(&x,&v,sizeof v);}else if constexpr(std::is_floating_point_v<T>){using U=std::conditional_t<sizeof(T)==4,uint32_t,uint64_t>;U v=U(u(sizeof v));std::memcpy(&x,&v,sizeof v);}else xio(*this,x);}
 template<class T,class... A> void operator()(T& x,A&... a){(*this)(x);((*this)(a),...);}
};
inline void xio(Writer& a,const S& x){uint64_t n=x.size();a(n);a.append(x.data(),x.size());}
inline void xio(Reader& a,S& x){uint64_t n;a(n);ck(n<=a.remaining(),"checkpoint string length");if(!a.input){x.assign(a.b.data()+a.pos,size_t(n));a.pos+=n;}else{x.resize(size_t(n));a.read_bytes(x.data(),size_t(n));}}
template<class A,class T,class U> void xio(A& a,std::pair<T,U>& x){a(x.first,x.second);}
template<class A,class... T> void xio(A& a,std::tuple<T...>& x){std::apply([&](auto&... v){a(v...);},x);}
template<class A,class T,size_t N> void xio(A& a,std::array<T,N>& x){for(auto& v:x)a(v);}
template<class T> void xio(Writer& a,std::vector<T>& x){uint64_t n=x.size();a(n);for(size_t i=0;i<x.size();++i){if constexpr(std::is_same_v<T,bool>){bool v=x[i];a(v);}else a(x[i]);}}
template<class T> void xio(Reader& a,std::vector<T>& x){uint64_t n;a(n);ck(n<=a.remaining()&&n<=10000000,"checkpoint vector length");x.resize(size_t(n));for(size_t i=0;i<x.size();++i){if constexpr(std::is_same_v<T,bool>){bool v;a(v);x[i]=v;}else a(x[i]);}}
template<class K,class V> void xio(Writer& a,std::map<K,V>& x){uint64_t n=x.size();a(n);for(auto& p:x){K k=p.first;a(k,p.second);}}
template<class K,class V> void xio(Reader& a,std::map<K,V>& x){uint64_t n;a(n);ck(n<=a.remaining()&&n<=10000000,"checkpoint map length");x.clear();for(uint64_t i=0;i<n;++i){K k{};V v{};a(k,v);ck(x.emplace(std::move(k),std::move(v)).second,"checkpoint duplicate map key");}}
template<class K> void xio(Writer& a,std::set<K>& x){uint64_t n=x.size();a(n);for(K k:x)a(k);}
template<class K> void xio(Reader& a,std::set<K>& x){uint64_t n;a(n);ck(n<=a.remaining()&&n<=10000000,"checkpoint set length");x.clear();for(uint64_t i=0;i<n;++i){K k{};a(k);ck(x.emplace(std::move(k)).second,"checkpoint duplicate set key");}}
template<class A> void xio(A& a,pnet69::Species& s){a(s.name,s.maturity,s.eff,s.max);}
template<class A> void xio(A& a,Plan& p){a(p.site,p.community,p.eco);}
template<class A> void xio(A& a,pnet57::Season& s){a(s.adj,s.last,s.lo,s.hi,s.shape,s.history);uint64_t n=s.initialized?5:0; if constexpr(std::is_same_v<A,Reader>){a(n);ck(n==0||n==5,"checkpoint IMAX");s.initialized=n==5;s.frad.fill(0.f);s.seen=0;}else a(n);for(size_t i=0;i<n;++i)a(s.frad[i]);uint64_t k=n;a(k);ck(k==n,"checkpoint seasonal size mismatch");for(size_t i=0;i<k;++i){bool v=(s.seen&(1u<<i))!=0;a(v);if constexpr(std::is_same_v<A,Reader>)if(v)s.seen|=uint8_t(1u<<i);}}
template<class A> void xio(A& a,Coh& z){a(z.bio,z.bmax,z.fol,z.nsc,z.ws,z.fs,z.age,z.leaf,z.fa,z.fd,z.fy,z.season);}
inline void xio(Writer& a,C& c){a(c.z,c.sp(),c.layer,c.cold_kill);}
inline void xio(Reader& a,C& c){S name;a(c.z,name,c.layer,c.cold_kill);ck(a.species_data!=nullptr,"checkpoint cohort catalog");c.species_name=species_key(*a.species_data,name);}
template<class A> void xio(A& a,pnet73::Pool& p){a(p.mass,p.decay,p.initial);}
template<class A> void xio(A& a,pnet73::Pools& p){a(p.litter,p.woody,p.respiration);}
inline void xio(Writer& a,Decisions& x){ck(a.decision_species!=nullptr,"checkpoint decision catalog");uint64_t n=x.size();a(n);size_t written=0;for(size_t i:a.decision_order)if(x.contains(i)){const S& k=a.decision_species->at(i);bool v=x.at(i);a(k,v);++written;}ck(written==n,"checkpoint decision index outside catalog");}
inline void xio(Reader& a,Decisions& x){uint64_t n;a(n);ck(a.decision_species&&n<=a.remaining()&&n<=a.decision_species->size(),"checkpoint decisions length");x.clear();for(uint64_t i=0;i<n;++i){S k;bool v;a(k,v);auto pos=a.decision_indices.find(k);ck(pos!=a.decision_indices.end()&&x.insert(pos->second,v),"checkpoint unknown/duplicate decision");}}
inline void xio(Writer& a,LandscapeSite& s){a(s.pools,s.water,s.surface,s.depth,s.frozen,s.snow,s.lai,s.par,s.cohorts);uint64_t n=s.slots.size();a(n);for(auto p:s.slots){if(p)a(*p);else{uint64_t zero=0;a(zero);}}a(s.free,s.decisions);}
inline void xio(Reader& a,LandscapeSite& s){a(s.pools,s.water,s.surface,s.depth,s.frozen,s.snow,s.lai,s.par,s.cohorts);uint64_t n;a(n);ck(a.species_data&&n<=a.remaining()&&n<=10000000,"checkpoint slots length");s.slots.resize(n);for(auto& p:s.slots){S name;a(name);p=name.empty()?nullptr:species_key(*a.species_data,name);}a(s.free,s.decisions);}
template<class A> void xio(A& a,Phase& p){a(p.time,p.start,p.reproduction,p.end,p.added,p.merged);}
template<class A> void xio(A& a,Last& l){a(l.aet.month,l.lo,l.hi,l.a,l.b,l.continuous);}
template<class A> void xio(A& a,pnet88::Traits& t){a(t.maturity,t.min_age,t.max_age,t.probability,t.fire);}
template<class A> void xio(A& a,Inputs& x){auto& d=x.d;ck(d.grows.empty()&&d.rest.empty()&&d.inits.empty()&&d.post.empty()&&d.ward.empty()&&d.init_events.empty(),"oracle state not supported");a(x.year,x.step,x.duration,x.seed,x.cell,x.comm,x.outputs,x.plan,x.ward,d.winter_std,d.defol,d.species,d.species_order,d.prevent,d.eco,d.soil,d.climate);if constexpr(std::is_same_v<A,Reader>)a(d.site_eco);else{uint64_t n=x.plan.size();a(n);std::vector<uint32_t> ix(n);std::iota(ix.begin(),ix.end(),uint32_t(0));std::sort(ix.begin(),ix.end(),[&](auto i,auto j){return x.plan[i].site<x.plan[j].site;});for(auto i:ix)a(x.plan[i].site,x.plan[i].eco);}if constexpr(std::is_same_v<A,Reader>){if(a.version==1){x.bin=x.step;for(auto p:x.plan){auto q=pnet69::coord(p.site);x.nr=std::max(x.nr,q.first);x.nc=std::max(x.nc,q.second);}return;}}a(x.nr,x.nc,x.bin,d.canopy_threshold,d.canopy_layers,d.cohort_defol,d.planting,d.excluded);if constexpr(std::is_same_v<A,Reader>){if(a.version>=3)a(x.regeneration.traits,x.regeneration.resprout,x.regeneration.serotiny,x.regeneration.enabled);}else if(!x.regeneration.traits.empty())a(x.regeneration.traits,x.regeneration.resprout,x.regeneration.serotiny,x.regeneration.enabled);
 // Ward keeps CK1-3 byte layout. CK4 is reserved for non-Ward modes.
 int mode=static_cast<int>(x.seeding);if constexpr(std::is_same_v<A,Reader>){if(a.version>=4){a(mode);ck(mode==1||mode==2,"checkpoint seed mode");x.seeding=static_cast<SeedMode>(mode);ck(!x.regeneration.traits.empty(),"checkpoint seed mode requires traits");}}else if(x.seeding!=SeedMode::Ward){ck(!x.regeneration.traits.empty(),"seed mode requires traits");a(mode);}}
inline uint64_t checksum(std::string_view b,size_t n){uint64_t h=14695981039346656037ull;for(size_t i=0;i<n;++i){h^=static_cast<unsigned char>(b[i]);h*=1099511628211ull;}return h;}
inline void xio(Writer& a,Sites105& sites){uint64_t n=sites.size();a(n);for(auto i:sites.order()){a(sites.key(i),sites.by_index(i));}}
inline void xio(Reader& a,Sites105& sites){uint64_t n;a(n);ck(n==sites.size()&&n<=a.remaining(),"checkpoint sites length");std::vector<bool> seen(n);for(uint64_t i=0;i<n;++i){S key;a(key);auto ix=sites.index(key);ck(ix<n&&!seen[ix],"checkpoint duplicate or unknown site");seen[ix]=true;a(sites.by_index(ix));}}
inline void encode(Session& s,Writer& w){s.valid();s.flush();auto& e=s.engine;ck(e.recruitment_block_cells.empty() && e.recruitment_block_species.empty() && e.explicit_serotiny_species.empty() && e.strict_serotiny_species.empty() && e.serotiny_arrivals.empty(),"Cannot checkpoint an active recruitment boundary");const char* magic=e.x.seeding!=SeedMode::Ward?"PNET80CK4":e.x.regeneration.traits.empty()?"PNET80CK2":"PNET80CK3";w.append(magic,9);auto rng=e.rng.encode();w.decision_species=&e.x.d.species_order;for(size_t i=0;i<w.decision_species->size();++i)w.decision_order.push_back(i);std::sort(w.decision_order.begin(),w.decision_order.end(),[&](size_t i,size_t j){return w.decision_species->at(i)<w.decision_species->at(j);});w(e.x,e.time,e.pairs,e.rng.draws,rng,e.last,e.sites,s.phases,s.finished);}
inline S save(Session& s){Writer w;encode(s,w);auto h=checksum(w.b,w.b.size());w(h);return std::move(w.b);}
// Complete legacy checkpoint in bounded chunks; caller owns stream and atomic publication.
inline uint64_t save_stream(Session& s,std::ostream& out){Writer w;w.output=&out;w.b.reserve(Writer::chunk);encode(s,w);w.flush_chunk();auto h=w.hash;w(h);w.flush_chunk();out.flush();if(!out)throw std::runtime_error("checkpoint stream flush");return w.bytes;}
inline int checkpoint_version(std::string_view magic){if(magic=="PNET80CK1")return 1;if(magic=="PNET80CK2")return 2;if(magic=="PNET80CK3")return 3;if(magic=="PNET80CK4")return 4;throw std::runtime_error("unsupported checkpoint version");}
inline std::unique_ptr<Session> decode(Reader& r,uint64_t expected,S trace=""){
 char magic[9];r.read_bytes(magic,9);r.version=checkpoint_version(std::string_view(magic,9));Inputs x{};int t;uint64_t pairs,draws;S rng;Last last;std::vector<Phase> phases;bool finished;
 r(x);r.species_data=&x.d;r.decision_species=&x.d.species_order;for(size_t i=0;i<r.decision_species->size();++i)ck(r.decision_indices.emplace(r.decision_species->at(i),i).second,"duplicate decision species");r(t,pairs,draws,rng,last);auto s=std::make_unique<Session>(std::move(x),"",Session::ResumeTag{});auto& e=s->engine;r.species_data=&e.x.d;r.decision_species=&e.x.d.species_order;r(e.sites,phases,finished);ck(r.remaining()==0,"checkpoint trailing data");if(r.input)ck(r.hash==expected,"checkpoint checksum mismatch during decode");ck(e.x.step>0&&e.x.duration>=0&&t>=0&&t<=e.x.duration&&t%e.x.step==0&&(!finished||t==e.x.duration),"checkpoint calendar");ck(phases.size()==size_t(t/e.x.step+1)&&!phases.empty()&&phases.back().end==draws&&pairs<=draws/2,"checkpoint phases");for(size_t i=0;i<phases.size();++i){auto p=phases[i];ck(p.time==int(i)*e.x.step&&(i?p.start>=phases[i-1].end:p.start==0)&&p.start<=p.reproduction&&p.reproduction<=p.end,"checkpoint phase sequence");}ck(!finished||trace.empty(),"finished checkpoint cannot start trace");
 if(!trace.empty()){s->sink.out.open(trace);ck(bool(s->sink.out),"output");s->sink.enabled=true;s->sink.out<<"time\tevent\ttarget\tspecies\tother\tvalue\tdetail\n";}e.time=t;e.pairs=pairs;e.rng.restore(rng);e.rng.draws=draws;e.last=last;s->phases=std::move(phases);s->finished=finished;return s;
}
inline std::unique_ptr<Session> restore(std::string_view b,S trace=""){
 ck(b.size()>=17,"truncated checkpoint");checkpoint_version(b.substr(0,9));Reader tail(b,b.size()-8);uint64_t h;tail(h);ck(h==checksum(b,b.size()-8),"checkpoint checksum mismatch");Reader r(b.substr(0,b.size()-8));return decode(r,h,std::move(trace));
}
// Two-pass bounded restoration: validate before allocating decoded state, then
// recheck the checksum over the bytes actually consumed by the parser.
inline std::unique_ptr<Session> restore_stream(std::istream& in,S trace=""){
 in.seekg(0,std::ios::end);auto length=in.tellg();ck(length>=std::streamoff(17),"truncated checkpoint or non-seekable stream");ck(uintmax_t(length)<=std::numeric_limits<size_t>::max(),"checkpoint too large");size_t n=size_t(length)-8;
 in.seekg(0);ck(bool(in),"checkpoint seek");std::vector<char> block(Writer::chunk);uint64_t h=14695981039346656037ull;size_t left=n;
 while(left){size_t k=std::min(left,block.size());in.read(block.data(),static_cast<std::streamsize>(k));ck(bool(in),"checkpoint stream read");for(size_t i=0;i<k;++i){h^=static_cast<unsigned char>(block[i]);h*=1099511628211ull;}left-=k;}
 char trailer[8];in.read(trailer,8);ck(bool(in),"checkpoint checksum read");Reader tail(std::string_view(trailer,8));uint64_t expected;tail(expected);ck(h==expected,"checkpoint checksum mismatch");
 in.seekg(0);ck(bool(in),"checkpoint seek");Reader r(in,n);return decode(r,expected,std::move(trace));
}
}
