#pragma once
#include "pnet64_trajectory.h"
#include "pnet69_ward.h"
namespace pnet70 {
using namespace pnet64;
inline std::map<S,std::pair<int,int>> chain(S dir,S parameter,S report,S species,S wardfile){
 Carry carry;std::vector<S> recruits;std::map<S,std::pair<int,int>> all;
 std::ofstream phase(report+"_phases.tsv");ck(bool(phase),"phase report");phase<<"time\tfirst\treproduction\tend\tadded\tfocal_recruits\n";
 auto add=[&](S k,bool ok){auto &a=all[k];a.first+=ok;a.second++;ck(ok,k);};
 auto before=[&](const pnet69::Result& z,pnet69::Snapshot& st){
  int g=z.time/10;S name=std::to_string(g), file=dir+"/grow"+name+".tsv";
  uint64_t off=0,restart=0;{auto b=load(file);auto refs=ev(b,"RNG");ck(!refs.empty(),"local RNG refs");auto position=[&](const Row* row){auto id=std::stoull(row->key);ck(id>=z.first_id&&id<=z.last_id,"focal call outside global Grow");return z.first+2*(id-z.first_id);};off=position(refs.front());if(g==1){for(auto q:refs)if(q->phase!="GROW_SETUP"){restart=position(q);break;}ck(restart>off,"first Grow restart");}}
  auto res=run(file,parameter,report+"_grow"+name+".tsv",off,restart,&carry,recruits,species);
  for(auto x:res)all["grow"+name+"/"+x.first]=x.second;
  std::map<S,std::vector<int>> ages;for(auto& x:carry.cohorts)ages[x.first.first].push_back(x.first.second);
  for(auto& x:carry.decisions){auto& state=st.at({{9,9},x.first});auto a=ages[x.first],b=state.ages;std::sort(a.begin(),a.end());std::sort(b.begin(),b.end());add("coupling/focal_ages",a==b);add("coupling/focal_establishment",x.second==state.est);state.ages=a;state.est=x.second;}
  ck(carry.decisions.size()==16,"focal species count");
 };
 auto after=[&](const pnet69::Result& z){
  auto &w=all["ward/events"];w.first+=z.exact;w.second+=z.observed;
  auto &m=all["ward/maturity"];m.first+=z.maturity_exact;m.second+=z.maturity_checks;
  ck(z.expected==z.observed&&z.exact==z.observed&&z.maturity_exact==z.maturity_checks,"Ward "+z.first_diff);
  add("ward/phase_first_pair",true);add("ward/phase_last_pair",true);if(z.time>10)add("ward/phase_continuity",true);
  ck(z.merged==0,"historical merging outside scope");recruits=z.focal_recruits;
  phase<<z.time<<"\t"<<z.first<<"\t"<<z.start<<"\t"<<z.end<<"\t"<<z.added<<"\t";for(size_t i=0;i<recruits.size();++i){if(i)phase<<";";phase<<recruits[i];}phase<<"\n";
 };
 auto z=pnet69::audit(wardfile,before,after);
 ck(z.size()==5,"five phases");return all;
}
}
