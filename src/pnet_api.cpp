#include <Rcpp.h>
#include "pnet80_checkpoint.h"
#include "pnet104_file.h"
namespace {
template<class T> T& get_handle(SEXP h,const char* tag){if(TYPEOF(h)!=EXTPTRSXP||R_ExternalPtrAddr(h)==nullptr||R_ExternalPtrTag(h)!=Rf_install(tag))Rcpp::stop("Invalid or expired PnET handle (use pnet_checkpoint and pnet_restore)");return *static_cast<T*>(R_ExternalPtrAddr(h));}
Rcpp::List phase(pnet79::Phase p){using Rcpp::_;return Rcpp::List::create(_["time"]=p.time,_["start"]=double(p.start),_["reproduction"]=double(p.reproduction),_["end"]=double(p.end),_["added"]=p.added,_["merged"]=p.merged);}
Rcpp::DataFrame groups(const std::map<std::string,std::pair<int,int>>& a){using Rcpp::_;std::vector<std::string> g;std::vector<int> exact,total;for(auto x:a){g.push_back(x.first);exact.push_back(x.second.first);total.push_back(x.second.second);}return Rcpp::DataFrame::create(_["group"]=g,_["exact"]=exact,_["total"]=total);}
Rcpp::DataFrame phase_table(const pnet79::Session& s){using Rcpp::_;std::vector<int> time,added,merged;std::vector<double> start,mid,end;for(auto p:s.phases){time.push_back(p.time);start.push_back(p.start);mid.push_back(p.reproduction);end.push_back(p.end);added.push_back(p.added);merged.push_back(p.merged);}return Rcpp::DataFrame::create(_["time"]=time,_["start"]=start,_["reproduction"]=mid,_["end"]=end,_["added"]=added,_["merged"]=merged);}
}
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet79_read_native(std::string a,std::string b){using Rcpp::_;Rcpp::XPtr<pnet79::Inputs> p(new pnet79::Inputs(pnet79::read_inputs(a,b)),true,Rf_install("pnet79_inputs"));return Rcpp::List::create(_["handle"]=p,_["metadata"]=Rcpp::List::create(_["startyear"]=p->year,_["duration"]=p->duration,_["timestep"]=p->step,_["seed"]=double(p->seed),_["cell_length"]=p->cell,_["active_cells"]=double(p->plan.size()),_["nrow"]=p->nr,_["ncol"]=p->nc,_["species"]=p->d.species_order));}
// [[Rcpp::export(rng = false)]]
SEXP pnet79_build_native(SEXP h,std::string path){auto& x=get_handle<pnet79::Inputs>(h,"pnet79_inputs");Rcpp::checkUserInterrupt();Rcpp::XPtr<pnet79::Session> p(new pnet79::Session(x,path),true,Rf_install("pnet79_landscape"));return p;}
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet79_step_native(SEXP h){auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");Rcpp::checkUserInterrupt();return phase(s.step());}
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet79_state_native(SEXP h){using Rcpp::_;auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");auto sr=pnet79::site_rows(s);auto cr=pnet79::cohort_rows(s);std::vector<std::string> id,eco,ci,sp;std::vector<int> row,col,n,rr,cc,index,age,layer,cold;std::vector<double> water,snow,lai,par,surface,depth,frozen,litter,woody,lk,wk,resp,bio,fol,nsc,bmax;
for(auto q:sr){id.push_back(q.site);eco.push_back(q.eco);row.push_back(q.row);col.push_back(q.col);n.push_back(q.n);water.push_back(q.water);snow.push_back(q.snow);lai.push_back(q.lai);par.push_back(q.par);surface.push_back(q.surface);depth.push_back(q.depth);frozen.push_back(q.frozen);litter.push_back(q.litter);woody.push_back(q.woody);lk.push_back(q.litter_k);wk.push_back(q.woody_k);resp.push_back(q.respiration);}
for(auto q:cr){ci.push_back(q.site);sp.push_back(q.sp);rr.push_back(q.row);cc.push_back(q.col);index.push_back(q.index);age.push_back(q.age);layer.push_back(q.layer);cold.push_back(q.cold);bio.push_back(q.biomass);fol.push_back(q.fol);nsc.push_back(q.nsc);bmax.push_back(q.bmax);}
return Rcpp::List::create(_["time"]=s.engine.time,_["rng_offset"]=double(s.engine.rng.draws),_["finished"]=s.finished,_["phases"]=phase_table(s),_["sites"]=Rcpp::DataFrame::create(_["site"]=id,_["ecoregion_code"]=eco,_["row"]=row,_["col"]=col,_["n_cohorts"]=n,_["water"]=water,_["snow"]=snow,_["lai"]=lai,_["par"]=par,_["surface_water"]=surface,_["frozen_depth"]=depth,_["frozen_water"]=frozen,_["litter"]=litter,_["woody"]=woody,_["litter_decay"]=lk,_["woody_decay"]=wk,_["heterotrophic_respiration"]=resp),_["cohorts"]=Rcpp::DataFrame::create(_["site"]=ci,_["species"]=sp,_["row"]=rr,_["col"]=cc,_["cohort_index"]=index,_["age"]=age,_["layer"]=layer,_["coldKill"]=cold,_["biomass_internal"]=bio,_["foliage"]=fol,_["nsc"]=nsc,_["biomassmax_internal"]=bmax));}
// [[Rcpp::export(rng = false)]]
Rcpp::DataFrame pnet79_finish_native(SEXP h){auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");s.finish();return phase_table(s);}
// [[Rcpp::export(rng = false)]]
Rcpp::DataFrame pnet79_compare_native(std::string a,std::string b,std::string c){return groups(pnet78::compare(a,b,c));}
// [[Rcpp::export(rng = false)]]
Rcpp::DataFrame pnet79_audit_native(std::string a,std::string b,std::string c,std::string d){return groups(pnet77::audit(a,b,c,d));}
// [[Rcpp::export(rng = false)]]
Rcpp::RawVector pnet80_checkpoint_native(SEXP h){auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");auto b=pnet80::save(s);Rcpp::RawVector out(b.size());std::memcpy(RAW(out),b.data(),b.size());return out;}
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet80_restore_native(Rcpp::RawVector raw,std::string trace){using Rcpp::_;std::string_view b(reinterpret_cast<const char*>(RAW(raw)),static_cast<size_t>(raw.size()));auto s=pnet80::restore(b,trace);auto& x=s->engine.x;auto meta=Rcpp::List::create(_["startyear"]=x.year,_["duration"]=x.duration,_["timestep"]=x.step,_["seed"]=double(x.seed),_["cell_length"]=x.cell,_["active_cells"]=double(x.plan.size()),_["nrow"]=x.nr,_["ncol"]=x.nc,_["species"]=x.d.species_order);Rcpp::XPtr<pnet79::Session> p(s.release(),true,Rf_install("pnet79_landscape"));return Rcpp::List::create(_["handle"]=p,_["metadata"]=meta);}
// [[Rcpp::export(rng = false)]]
double pnet104_checkpoint_file_native(SEXP h, std::string path){auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");Rcpp::checkUserInterrupt();return static_cast<double>(pnet104::save_file(s,std::filesystem::u8path(path)));}
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet104_restore_file_native(std::string path,std::string trace){using Rcpp::_;Rcpp::checkUserInterrupt();auto s=pnet104::restore_file(std::filesystem::u8path(path),trace);auto& x=s->engine.x;auto meta=Rcpp::List::create(_["startyear"]=x.year,_["duration"]=x.duration,_["timestep"]=x.step,_["seed"]=double(x.seed),_["cell_length"]=x.cell,_["active_cells"]=double(x.plan.size()),_["nrow"]=x.nr,_["ncol"]=x.nc,_["species"]=x.d.species_order);Rcpp::XPtr<pnet79::Session> p(s.release(),true,Rf_install("pnet79_landscape"));return Rcpp::List::create(_["handle"]=p,_["metadata"]=meta);}

#include "pnet81_projection.h"
#include "pnet104_projection.h"
namespace {
int projection_threads(){
 SEXP value=Rf_GetOption1(Rf_install("landisR.pnet.projection_threads"));
 if(value==R_NilValue)return 1;
 if((TYPEOF(value)!=INTSXP&&TYPEOF(value)!=REALSXP)||XLENGTH(value)!=1)Rcpp::stop("landisR.pnet.projection_threads must be an integer in 1..64");
 double n=Rcpp::as<double>(value);if(!std::isfinite(n)||n<1||n>64||std::floor(n)!=n)Rcpp::stop("landisR.pnet.projection_threads must be an integer in 1..64");
 return static_cast<int>(n);
}
}
namespace {
template<class Visit> Rcpp::List pnet104_projection_columns(pnet79::Session& s,size_t n,Visit visit){using Rcpp::_;
 if(n>static_cast<size_t>(std::numeric_limits<int>::max()))Rcpp::stop("projection too large for R data.frame");
 Rcpp::IntegerVector row(n),col(n),age(n),biomass(n);Rcpp::CharacterVector species(n);size_t i=0;
 visit([&](int r,int c,const std::string& sp,int a,int b){if(i>=n)Rcpp::stop("projection size changed");row[i]=r;col[i]=c;species[i]=sp;age[i]=a;biomass[i]=b;++i;});
 if(i!=n)Rcpp::stop("projection size changed");return Rcpp::List::create(_["cohorts"]=Rcpp::DataFrame::create(_["row"]=row,_["col"]=col,_["species"]=species,_["age"]=age,_["biomass"]=biomass),_["rng"]=Rcpp::List::create(_["state"]=s.engine.rng.encode(),_["offset"]=double(s.engine.rng.draws)));}
}
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet81_projection_native(SEXP h){using Rcpp::_;auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");int threads=projection_threads();if(threads==1)return pnet104_projection_columns(s,pnet104::projection_size(s),[&](auto sink){pnet104::visit_projection(s,sink);});std::vector<int> row,col,age,biomass;std::vector<std::string> species;for(auto q:pnet81::project_optional(s,threads)){row.push_back(q.row);col.push_back(q.col);age.push_back(q.age);biomass.push_back(q.biomass);species.push_back(q.sp);}return Rcpp::List::create(_["cohorts"]=Rcpp::DataFrame::create(_["row"]=row,_["col"]=col,_["species"]=species,_["age"]=age,_["biomass"]=biomass),_["rng"]=Rcpp::List::create(_["state"]=s.engine.rng.encode(),_["offset"]=double(s.engine.rng.draws)));}
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet885_projection_cells_native(SEXP h, Rcpp::IntegerVector ids){using Rcpp::_;auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");int threads=projection_threads();auto selection=Rcpp::as<std::vector<int>>(ids);if(threads==1)return pnet104_projection_columns(s,pnet104::projection_size(s,selection),[&](auto sink){pnet104::visit_projection(s,selection,sink);});std::vector<int> row,col,age,biomass;std::vector<std::string> species;for(auto q:pnet81::project_cells_optional(s,selection,threads)){row.push_back(q.row);col.push_back(q.col);age.push_back(q.age);biomass.push_back(q.biomass);species.push_back(q.sp);}return Rcpp::List::create(_["cohorts"]=Rcpp::DataFrame::create(_["row"]=row,_["col"]=col,_["species"]=species,_["age"]=age,_["biomass"]=biomass),_["rng"]=Rcpp::List::create(_["state"]=s.engine.rng.encode(),_["offset"]=double(s.engine.rng.draws)));}

#include "pnet82_disturbance.h"
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet82_prepare_native(SEXP h,std::string rng,double offset,Rcpp::DataFrame edits,Rcpp::NumericVector loss){
 using Rcpp::_;auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");
 Rcpp::IntegerVector row=edits["row"],col=edits["col"],age=edits["age"],reduction=edits["reduction"];Rcpp::CharacterVector species=edits["species"];
 if(loss.size()!=3){Rcpp::stop("three loss fractions required");}
 std::vector<pnet82::Edit> a;
 for(R_xlen_t i=0;i<row.size();++i)a.push_back({pnet69::loc({row[i],col[i]}),Rcpp::as<std::string>(species[i]),age[i],reduction[i]});
 auto r=pnet82::prepare(s,rng,offset,a,{float(loss[0]),float(loss[1]),float(loss[2])});return Rcpp::List::create(_["killed"]=r.killed,_["partial"]=r.partial,_["external_draws"]=double(r.external_draws));
}
// Test-only generator for a synthetic external extension; no R RNG use.
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet82_advance_rng_native(std::string state,double offset,int n){if(n<0)Rcpp::stop("negative draws");landis_rng::Stream r(0);r.restore(state);r.draws=landis_rng::Stream::offset(offset);for(int i=0;i<n;++i)r.next_double();return Rcpp::List::create(Rcpp::_["state"]=r.encode(),Rcpp::_["offset"]=double(r.draws));}

// [[Rcpp::export(rng = false)]]
Rcpp::List pnet84_prepare_native(SEXP h,std::string rng,double offset,Rcpp::DataFrame edits,Rcpp::NumericVector loss,Rcpp::DataFrame affected,int mode){
 using Rcpp::_;auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");
 Rcpp::IntegerVector row=edits["row"],col=edits["col"],age=edits["age"],reduction=edits["reduction"];Rcpp::CharacterVector species=edits["species"];
 if(loss.size()!=3){Rcpp::stop("three loss fractions required");}
 std::vector<pnet82::Edit> a;
 for(R_xlen_t i=0;i<row.size();++i)a.push_back({pnet69::loc({row[i],col[i]}),Rcpp::as<std::string>(species[i]),age[i],reduction[i]});
 Rcpp::IntegerVector ar=affected["row"],ac=affected["col"];Rcpp::NumericVector w=affected["woody"],l=affected["litter"];
 std::map<std::string,pnet82::DeadLoss> dead;
 for(R_xlen_t i=0;i<ar.size();++i)if(!dead.emplace(pnet69::loc({ar[i],ac[i]}),pnet82::DeadLoss{double(w[i]),double(l[i])}).second)Rcpp::stop("duplicate affected cell");
 std::map<std::string,pnet82::Loss> live;
 if(affected.containsElementNamed("wood")){Rcpp::NumericVector ww=affected["wood"],rr=affected["root"],ff=affected["foliage"];for(R_xlen_t i=0;i<ar.size();++i)live.emplace(pnet69::loc({ar[i],ac[i]}),pnet82::Loss{float(ww[i]),float(rr[i]),float(ff[i])});}
 auto r=pnet82::prepare(s,rng,offset,a,{float(loss[0]),float(loss[1]),float(loss[2])},dead,mode,live);
 return Rcpp::List::create(_["killed"]=r.killed,_["partial"]=r.partial,_["external_draws"]=double(r.external_draws),_["affected"]=r.affected,_["allocations"]=r.allocations,_["dead_woody_lost"]=r.dead_woody_lost,_["dead_litter_lost"]=r.dead_litter_lost);
}

#include "pnet85_catalog.h"
// [[Rcpp::export(rng = false)]]
Rcpp::DataFrame pnet85_species_native(SEXP h){
 auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");
 std::vector<std::string> sp;std::vector<int> l,m,e,d;
 for(auto q:pnet85::species(s)){sp.push_back(q.species);l.push_back(q.longevity);m.push_back(q.maturity);e.push_back(q.effective);d.push_back(q.max);}
 return Rcpp::DataFrame::create(Rcpp::_["species"]=sp,Rcpp::_["longevity"]=l,Rcpp::_["maturity"]=m,Rcpp::_["effective_seed_distance"]=e,Rcpp::_["max_seed_distance"]=d);
}

#include "pnet86_forcing.h"
// [[Rcpp::export(rng = false)]]
void pnet86_forcing_native(SEXP h,Rcpp::DataFrame climate,Rcpp::DataFrame species,Rcpp::DataFrame defol,Rcpp::DataFrame plants,Rcpp::DataFrame exclude){
 auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");std::vector<pnet86::ClimateEdit> ce;std::vector<pnet86::SpeciesEdit> se;std::vector<pnet86::DefolEdit> de;std::vector<pnet86::Plant> pl;std::vector<std::string> ex;
 Rcpp::CharacterVector eco=climate["ecoregion_code"];Rcpp::IntegerVector yr=climate["year"],mo=climate["month"];Rcpp::NumericVector mn=climate["tmin"],mx=climate["tmax"],pa=climate["par"],co=climate["co2"],o3=climate["o3"],pr=climate["prec"];
 for(R_xlen_t i=0;i<eco.size();++i)ce.push_back({Rcpp::as<std::string>(eco[i]),yr[i],mo[i],float(mn[i]),float(mx[i]),float(pa[i]),float(co[i]),float(o3[i]),float(pr[i])});
 Rcpp::CharacterVector sp=species["species"],param=species["parameter"];Rcpp::NumericVector val=species["value"];for(R_xlen_t i=0;i<sp.size();++i)se.push_back({Rcpp::as<std::string>(sp[i]),Rcpp::as<std::string>(param[i]),float(val[i])});
 Rcpp::IntegerVector dr=defol["row"],dc=defol["col"],da=defol["age"];Rcpp::CharacterVector ds=defol["species"];Rcpp::NumericVector df=defol["fraction"];for(R_xlen_t i=0;i<dr.size();++i)de.push_back({pnet69::loc({dr[i],dc[i]}),Rcpp::as<std::string>(ds[i]),da[i],float(df[i])});
 Rcpp::IntegerVector rr=plants["row"],cc=plants["col"];Rcpp::CharacterVector ps=plants["species"];for(R_xlen_t i=0;i<rr.size();++i)pl.push_back({pnet69::loc({rr[i],cc[i]}),Rcpp::as<std::string>(ps[i])});
 Rcpp::IntegerVector er=exclude["row"],ec=exclude["col"];for(R_xlen_t i=0;i<er.size();++i)ex.push_back(pnet69::loc({er[i],ec[i]}));pnet86::forcing(s,ce,se,de,pl,ex);
}

#include "pnet88_callbacks.h"
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet88_rng_native(SEXP h){
 auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");
 return Rcpp::List::create(Rcpp::_["state"]=s.engine.rng.encode(),Rcpp::_["offset"]=double(s.engine.rng.draws));
}
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet88_apply_native(SEXP h,Rcpp::DataFrame a,std::string rng,double offset,bool regeneration,bool observe){
 using Rcpp::_;auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");
 Rcpp::IntegerVector id=a["callback_id"],row=a["row"],col=a["col"],age=a["age"],requested=a["requested"],above=a["above"];
 Rcpp::CharacterVector type=a["type"],species=a["species"];
 Rcpp::NumericVector w=a["wood"],r=a["root"],f=a["foliage"],dw=a["woody"],dl=a["litter"];
 std::vector<pnet88::Callback> events;events.reserve(id.size());
 for(R_xlen_t i=0;i<id.size();++i)events.push_back({id[i],pnet69::loc({row[i],col[i]}),Rcpp::as<std::string>(type[i]),Rcpp::as<std::string>(species[i]),age[i],requested[i],above[i],{float(w[i]),float(r[i]),float(f[i])},{dw[i],dl[i]}});
 auto result=pnet88::apply(s,events,rng,offset,regeneration,observe);auto& z=result.totals;
 std::vector<int> ids,rr,cc,ages;std::vector<std::string> types,spp;std::vector<double> fraction,wb,lb,wa,la;std::vector<int> killed;
 for(const auto& ob:result.observations){auto q=pnet69::coord(ob.site);ids.push_back(ob.id);rr.push_back(q.first);cc.push_back(q.second);types.push_back(ob.type);spp.push_back(ob.species);ages.push_back(ob.age);fraction.push_back(ob.fraction);killed.push_back(ob.killed);wb.push_back(ob.wood_before);lb.push_back(ob.litter_before);wa.push_back(ob.wood_after);la.push_back(ob.litter_after);}
 return Rcpp::List::create(_["killed"]=z.killed,_["partial"]=z.partial,_["zero"]=z.allocations-z.killed-z.partial,_["external_draws"]=double(z.external_draws),_["affected"]=z.affected,_["allocations"]=z.allocations,_["dead_woody_lost"]=z.dead_woody_lost,_["dead_litter_lost"]=z.dead_litter_lost,_["events"]=Rcpp::DataFrame::create(_["callback_id"]=ids,_["row"]=rr,_["col"]=cc,_["type"]=types,_["species"]=spp,_["age"]=ages,_["fraction"]=fraction,_["killed"]=killed,_["woody_before"]=wb,_["litter_before"]=lb,_["woody_after"]=wa,_["litter_after"]=la));
}

#include "pnet883_journal.h"
// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector pnet883_order_native(Rcpp::DataFrame a,Rcpp::LogicalVector age_only){
 Rcpp::IntegerVector v=a["visit"],c=a["cell_id"],age=a["age"],b=a["above"],r=a["requested"];
 Rcpp::CharacterVector sp=a["species"];std::vector<pnet883::Request> q;q.reserve(v.size());
 if(age_only.size()!=v.size())Rcpp::stop("Invalid request modes");
 for(R_xlen_t i=0;i<v.size();++i){if(age_only[i]==NA_LOGICAL||sp[i]==NA_STRING)Rcpp::stop("Invalid request mode or species");q.push_back({v[i],c[i],age[i],b[i],r[i],Rcpp::as<std::string>(sp[i]),age_only[i]==TRUE});}
 auto order=pnet883::allocation_order(q);for(auto& i:order)++i;return Rcpp::wrap(order);
}

#include "pnet107_grid.h"
// [[Rcpp::export(rng = false)]]
Rcpp::List pnet107_grid_native(SEXP h){
 using Rcpp::_;auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");
 s.valid();auto n=s.engine.x.plan.size();
 if(n>static_cast<size_t>(std::numeric_limits<int>::max()))Rcpp::stop("grid too large for R data.frame");
 Rcpp::IntegerVector row(n),col(n);Rcpp::CharacterVector eco(n);size_t i=0;
 pnet107::visit_grid(s,[&](int r,int c,const std::string& e){row[i]=r;col[i]=c;eco[i]=e;++i;});
 return Rcpp::List::create(_["time"]=s.engine.time,_["sites"]=Rcpp::DataFrame::create(_["row"]=row,_["col"]=col,_["ecoregion_code"]=eco));
}
// [[Rcpp::export(rng = false)]]
bool pnet107_live_native(SEXP h){return TYPEOF(h)==EXTPTRSXP && R_ExternalPtrAddr(h)!=nullptr && R_ExternalPtrTag(h)==Rf_install("pnet79_landscape");}
// [[Rcpp::export(rng = false)]]
int pnet107_time_native(SEXP h){auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");s.valid();return s.engine.time;}

#include "pnet108_csr.h"
// [[Rcpp::export(rng = false)]]
bool pnet108_csr_equal_native(SEXP h, Rcpp::List csr){
 auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");
 Rcpp::List store=csr["states"];
 if(Rcpp::as<std::string>(store["format"])!="landisR52/state-csr-v3")return false;
 Rcpp::CharacterVector names=csr["species"];
 if(static_cast<size_t>(names.size())!=s.engine.x.d.species_order.size())return false;
 for(R_xlen_t j=0;j<names.size();++j)if(Rcpp::as<std::string>(names[j])!=s.engine.x.d.species_order[static_cast<size_t>(j)])return false;
 Rcpp::IntegerVector ids=csr["cell_id"], state=csr["cell_state"], offset=store["offset"], sp=store["species_id"];
 Rcpp::NumericVector age=store["age"], bio=store["biomass"];
 return pnet108::csr_equal(s,ids,state,offset,sp,age,bio);
}

// [[Rcpp::export(rng = false)]]
void pnet_arch34_recruitment_native(SEXP h,Rcpp::DataFrame cells,Rcpp::DataFrame species){
 auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");s.valid();auto& e=s.engine;
 if(s.finished||e.time>=e.x.duration) Rcpp::stop("Closed recruitment boundary");
 std::set<std::string> whole;std::set<std::pair<std::string,std::string>> specific;
 Rcpp::IntegerVector r=cells["row"],c=cells["col"],sr=species["row"],sc=species["col"];
 Rcpp::CharacterVector sp=species["species"];
 for(R_xlen_t i=0;i<r.size();++i){auto key=pnet69::loc({r[i],c[i]});if(!e.sites.count(key))Rcpp::stop("Inactive recruitment cell");whole.insert(key);}
 for(R_xlen_t i=0;i<sr.size();++i){auto key=pnet69::loc({sr[i],sc[i]});auto name=Rcpp::as<std::string>(sp[i]);if(!e.sites.count(key)||!e.x.d.species.count(name))Rcpp::stop("Unknown recruitment cell or species");specific.emplace(key,name);}
 e.recruitment_block_cells=std::move(whole);e.recruitment_block_species=std::move(specific);
}

// [[Rcpp::export(rng = false)]]
void pnet_arch34_serotiny_native(SEXP h,Rcpp::CharacterVector selected,Rcpp::CharacterVector strict,Rcpp::DataFrame arrivals){
 auto& s=get_handle<pnet79::Session>(h,"pnet79_landscape");s.valid();auto& e=s.engine;
 if(s.finished||e.time>=e.x.duration) Rcpp::stop("Closed serotiny boundary");
 std::set<std::string> all,block;std::map<std::pair<std::string,std::string>,double> seeds;
 for(R_xlen_t i=0;i<selected.size();++i){auto sp=Rcpp::as<std::string>(selected[i]);if(!e.x.d.species.count(sp)||!all.insert(sp).second)Rcpp::stop("Invalid explicit serotiny species");}
 for(R_xlen_t i=0;i<strict.size();++i){auto sp=Rcpp::as<std::string>(strict[i]);if(!all.count(sp))Rcpp::stop("Unknown strict species");block.insert(sp);}
 Rcpp::IntegerVector r=arrivals["row"],c=arrivals["col"];Rcpp::CharacterVector sp=arrivals["species"];Rcpp::NumericVector prob=arrivals["probability"];
 for(R_xlen_t i=0;i<r.size();++i){auto site=pnet69::loc({r[i],c[i]});auto name=Rcpp::as<std::string>(sp[i]);double v=prob[i];if(!e.sites.count(site)||!all.count(name)||!std::isfinite(v)||v<=0||v>1||!seeds.emplace(std::make_pair(site,name),v).second)Rcpp::stop("Invalid serotiny arrival");}
 e.explicit_serotiny_species=std::move(all);e.strict_serotiny_species=std::move(block);e.serotiny_arrivals=std::move(seeds);
}
