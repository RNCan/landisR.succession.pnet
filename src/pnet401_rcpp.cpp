// LANDIS-II v7 PnET-Succession 4.0.1: source-derived elementary kernels.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include "legacy9022/pnet401_core.h"
using namespace Rcpp;

// [[Rcpp::export]]
DataFrame pnet401_birth_cpp(NumericVector initial_nsc, NumericVector dnsc,
                             NumericVector frac_below_g, NumericVector fr_act_wd) {
  const int n=initial_nsc.size();
  if (dnsc.size()!=n || frac_below_g.size()!=n || fr_act_wd.size()!=n)
    stop("PnET birth inputs must have equal lengths (no silent recycling)");
  IntegerVector age(n), cold_kill(n);
  NumericVector nsc(n), total_biomass(n), biomassmax(n), fol(n), root(n), wood(n), factive(n);
  for(int i=0;i<n;++i) {
    auto z=pnet401_legacy9022::born(static_cast<float>(initial_nsc[i]), static_cast<float>(dnsc[i]),
                         static_cast<float>(frac_below_g[i]), static_cast<float>(fr_act_wd[i]));
    age[i]=z.age; nsc[i]=z.nsc; total_biomass[i]=z.total_biomass;
    biomassmax[i]=z.biomassmax; fol[i]=z.foliage; root[i]=z.root; wood[i]=z.wood;
    factive[i]=z.factive; cold_kill[i]=z.cold_kill;
  }
  return DataFrame::create(_["age"]=age, _["nsc"]=nsc,
    _["total_biomass"]=total_biomass, _["biomassmax"]=biomassmax,
    _["fol"]=fol, _["root"]=root, _["wood"]=wood,
    _["factive"]=factive, _["cold_kill"]=cold_kill);
}

// [[Rcpp::export]]
NumericVector pnet401_fage_cpp(IntegerVector age, IntegerVector longevity,
                                NumericVector psn_age_red) {
  const int n=age.size();
  if(longevity.size()!=n || psn_age_red.size()!=n) stop("Unequal lengths");
  NumericVector out(n);
  for(int i=0;i<n;++i) out[i]=pnet401_legacy9022::fage(age[i], longevity[i], static_cast<float>(psn_age_red[i]));
  return out;
}

// [[Rcpp::export]]
NumericVector pnet401_frad_cpp(NumericVector radiation, NumericVector half_sat) {
  const int n=radiation.size();
  if(half_sat.size()!=n) stop("Unequal lengths");
  NumericVector out(n);
  for(int i=0;i<n;++i) out[i]=pnet401_legacy9022::frad(static_cast<float>(radiation[i]), static_cast<float>(half_sat[i]));
  return out;
}

// [[Rcpp::export]]
NumericVector pnet401_fwater_cpp(NumericVector h1, NumericVector h2,
                                 NumericVector h3, NumericVector h4,
                                 NumericVector pressure_head) {
  const int n=pressure_head.size();
  if(h1.size()!=n || h2.size()!=n || h3.size()!=n || h4.size()!=n)
    stop("Unequal lengths");
  NumericVector out(n);
  for(int i=0;i<n;++i)
    out[i]=pnet401_legacy9022::fwater(static_cast<float>(h1[i]), static_cast<float>(h2[i]),
                            static_cast<float>(h3[i]), static_cast<float>(h4[i]),
                            static_cast<float>(pressure_head[i]));
  return out;
}

// [[Rcpp::export]]
NumericVector pnet401_nsc_fraction_cpp(NumericVector nsc, NumericVector fol,
                                       NumericVector biomass, NumericVector factive) {
  const int n=nsc.size();
  if(fol.size()!=n || biomass.size()!=n || factive.size()!=n) stop("Unequal lengths");
  NumericVector out(n);
  for(int i=0;i<n;++i)
    out[i]=pnet401_legacy9022::nsc_fraction(static_cast<float>(nsc[i]), static_cast<float>(fol[i]),
               static_cast<float>(biomass[i]), static_cast<float>(factive[i]));
  return out;
}

// [[Rcpp::export]]
NumericVector pnet401_add_water_cpp(NumericVector water, NumericVector add_mm,
                                    NumericVector depth_mm) {
  const int n=water.size();
  if(add_mm.size()!=n || depth_mm.size()!=n) stop("Unequal lengths");
  NumericVector out(n);
  for(int i=0;i<n;++i)
    out[i]=pnet401_legacy9022::add_water(static_cast<float>(water[i]), static_cast<float>(add_mm[i]),
                              static_cast<float>(depth_mm[i]));
  return out;
}

// [[Rcpp::export]]
NumericMatrix pnet401_lai_cpp(NumericVector foliage, NumericVector slwmax,
                              NumericVector slwdel, int imax) {
  const int n=foliage.size();
  if(slwmax.size()!=n || slwdel.size()!=n) stop("Unequal lengths");
  if(imax<=0 || imax>10000) stop("Invalid IMAX");
  NumericMatrix out(n,imax);
  for(int i=0;i<n;++i) {
    auto z=pnet401_legacy9022::lai_layers(static_cast<float>(foliage[i]),
               static_cast<float>(slwmax[i]), static_cast<float>(slwdel[i]), imax);
    for(int j=0;j<imax;++j) out(i,j)=z[static_cast<size_t>(j)];
  }
  return out;
}

// ----- Lot 02I: source-derived monthly climate and dormant carbon kernels -----
#include "legacy9022/pnet401_monthly.h"

// [[Rcpp::export]]
DataFrame pnet401_monthly_climate_cpp(IntegerVector doy, NumericVector latitude,
                                      NumericVector tmin, NumericVector tmax,
                                      NumericVector psn_min, NumericVector psn_opt,
                                      NumericVector psn_max, NumericVector q10,
                                      NumericVector maintenance_rate) {
  int n=doy.size();
  if(latitude.size()!=n || tmin.size()!=n || tmax.size()!=n ||
     psn_min.size()!=n || psn_opt.size()!=n || psn_max.size()!=n ||
     q10.size()!=n || maintenance_rate.size()!=n) stop("Monthly inputs must all have the same length");
  NumericVector tave(n),tday(n),vpd(n),daylen(n),temp_psn(n),temp_resp(n),
                maint(n),dayhours(n);
  for(int i=0;i<n;++i){
    auto z=pnet401_legacy9022::climate_factors(doy[i],latitude[i],(float)tmin[i],(float)tmax[i],
        (float)psn_min[i],(float)psn_opt[i],(float)psn_max[i],
        (float)q10[i],(float)maintenance_rate[i]);
    tave[i]=z.tave; tday[i]=z.tday; vpd[i]=z.vpd;
    daylen[i]=z.daylength_seconds;temp_psn[i]=z.ft_psn;
    temp_resp[i]=z.ft_resp_weighted;maint[i]=z.maint_resp_coefficient;
    dayhours[i]=z.dayhours;
  }
  return DataFrame::create(_["tave"]=tave,_["tday"]=tday,
      _["vpd"]=vpd,_["daylength_seconds"]=daylen,
      _["ftemp_psn"]=temp_psn,_["ftemp_resp"]=temp_resp,
      _["maint_coefficient"]=maint,_["dayhours"]=dayhours);
}

// [[Rcpp::export]]
DataFrame pnet401_dormant_months_cpp(NumericVector nsc_initial,
                  NumericVector woody_root_biomass, NumericVector psn_min,
                  NumericVector psn_opt, NumericVector psn_max,
                  IntegerVector doy, NumericVector tmin, NumericVector tmax,
                  double latitude, double q10, double maint_rate, int imax) {
  // Each cohort gets an uninterrupted sequence of months. No scans over
  // the landscape and no C++/R crossing per cohort or sublayer.
  int n=nsc_initial.size(), m=doy.size();
  if(woody_root_biomass.size()!=n||psn_min.size()!=n||psn_opt.size()!=n||psn_max.size()!=n||
     tmin.size()!=m||tmax.size()!=m||n<1||m<1||imax<1)
     stop("Invalid cohort/month dimensions");
  if((double)n*(double)m>2147483647.) stop("Output exceeds R vector length");
  int total=n*m;
  IntegerVector cohort_id(total),month_index(total);
  NumericVector nsc_end(total),maint_resp(total),ftemp_resp(total),
      ftemp_psn(total),tday(total),vpd(total);
  for(int i=0; i<n; ++i) {
    float nsc=(float)nsc_initial[i];
    for(int j=0; j<m; ++j) {
      auto c=pnet401_legacy9022::climate_factors(doy[j],latitude,(float)tmin[j],(float)tmax[j],
           (float)psn_min[i],(float)psn_opt[i],(float)psn_max[i],
           (float)q10,(float)maint_rate);
      auto state=pnet401_legacy9022::dormant_month(nsc,(float)woody_root_biomass[i],c.maint_resp_coefficient,imax);
      nsc=state.nsc_end;
      int k=i*m+j;
      cohort_id[k]=i+1;month_index[k]=j+1;
      nsc_end[k]=nsc;maint_resp[k]=state.respiration_total;
      ftemp_resp[k]=c.ft_resp_weighted;ftemp_psn[k]=c.ft_psn;
      tday[k]=c.tday;vpd[k]=c.vpd;
    }
  }
  return DataFrame::create(_["cohort_index"]=cohort_id,_["month_index"]=month_index,
    _["maintenance_respiration"]=maint_resp,_["nsc_end"]=nsc_end,
    _["ftemp_resp"]=ftemp_resp,_["ftemp_psn"]=ftemp_psn,
    _["tday"]=tday,_["vpd"]=vpd);
}

// [[Rcpp::export]]
DataFrame pnet401_canopy_layer_cpp(NumericVector par, NumericVector co2,
                NumericVector base_half_sat, NumericVector co2_half_sat_eff,
                NumericVector lai, NumericVector k) {
  int n=par.size();
  if(co2.size()!=n||base_half_sat.size()!=n||co2_half_sat_eff.size()!=n||
     lai.size()!=n||k.size()!=n) stop("Canopy vectors must be same length");
  NumericVector adj(n),f_rad(n),par_below(n);
  for(int i=0;i<n;++i) {
    auto z=pnet401_legacy9022::canopy_layer((float)par[i],(float)co2[i],
       (float)base_half_sat[i],(float)co2_half_sat_eff[i],(float)lai[i],(float)k[i]);
    adj[i]=z.adjusted_halfsat;f_rad[i]=z.frad;par_below[i]=z.par_after;
  }
  return DataFrame::create(_["adj_half_sat"]=adj,_["frad"]=f_rad,
                           _["par_below"]=par_below);
}

// ----- Lot 02J: first leaf-on month, followed by diagnostic-driven C closure -----
#include "legacy9022/pnet401_active.h"

// [[Rcpp::export]]
DataFrame pnet401_first_foliage_cpp(NumericVector nsc_before, NumericVector biomass,
   NumericVector active_fraction, NumericVector frac_fol, NumericVector cfrac_biomass,
   NumericVector maint_coefficient, NumericVector tmin, NumericVector leaf_on_min_t,
   NumericVector slwmax, NumericVector slwdel, int month, int imax) {
  int n=nsc_before.size();
  if(n<1 || biomass.size()!=n || active_fraction.size()!=n || frac_fol.size()!=n ||
     cfrac_biomass.size()!=n || maint_coefficient.size()!=n || tmin.size()!=n ||
     leaf_on_min_t.size()!=n || slwmax.size()!=n || slwdel.size()!=n)
     stop("First foliage inputs have inconsistent dimensions");
  NumericVector first_maint(n), ideal(n), fol(n), fol_c(n), nsc_after(n), lai(n);
  LogicalVector leaf_on(n);
  for(int i=0;i<n;++i) {
    auto x=pnet401_legacy9022::first_foliage_onset((float)nsc_before[i],(float)biomass[i],
        (float)active_fraction[i],(float)frac_fol[i],(float)cfrac_biomass[i],
        (float)maint_coefficient[i],(float)tmin[i],(float)leaf_on_min_t[i],
        (float)slwmax[i],(float)slwdel[i],month,imax);
    first_maint[i]=x.maintenance_first_layer; ideal[i]=x.ideal_foliage;
    fol[i]=x.foliage;fol_c[i]=x.carbon_to_foliage;
    nsc_after[i]=x.nsc_after_foliage; lai[i]=x.lai_total;leaf_on[i]=x.leaf_on;
  }
  return DataFrame::create(_["first_maintenance"]=first_maint,
    _["ideal_foliage"]=ideal, _["foliage"]=fol,
    _["foliage_carbon_cost"]=fol_c,_["nsc_after_first_allocation"]=nsc_after,
    _["lai_total"]=lai,_["leaf_on"]=leaf_on);
}

// [[Rcpp::export]]
DataFrame pnet401_first_active_carbon_closure_cpp(NumericVector nsc_april,
    NumericVector fol_april,NumericVector fol_may,NumericVector cfrac_biomass,
    NumericVector maintenance_total,NumericVector net_psn_total) {
  int n=nsc_april.size();
  if(n<1||fol_april.size()!=n||fol_may.size()!=n||cfrac_biomass.size()!=n||
    maintenance_total.size()!=n||net_psn_total.size()!=n)
    stop("Monthly carbon closure inputs have inconsistent dimensions");
  NumericVector nsc(n),delta(n),alloc(n);
  for(int i=0;i<n;++i){
    auto z=pnet401_legacy9022::close_first_active_month((float)nsc_april[i],
        (float)fol_april[i],(float)fol_may[i],(float)cfrac_biomass[i],
        (float)maintenance_total[i],(float)net_psn_total[i]);
    nsc[i]=z.nsc_end;delta[i]=z.delta_carbon;alloc[i]=z.carbon_to_foliage;
  }
  return DataFrame::create(_["nsc_end"]=nsc,_["delta_carbon"]=delta,
                           _["foliage_carbon_cost"]=alloc);
}

// ----- Lot 02K: first active-month independently calculated photosynthetic fluxes -----
#include "legacy9022/pnet401_psn_02k.h"

// [[Rcpp::export]]
DataFrame pnet401_first_may_psn_cpp(NumericVector foliage, NumericVector lai,
 NumericVector frad_mean,NumericVector pressure_head,
 IntegerVector age,IntegerVector longevity,NumericVector psn_age_red,
 NumericVector h3,NumericVector h4,NumericVector fol_n,
 NumericVector amax_a,NumericVector amax_b,
 NumericVector dvpd1, NumericVector dvpd2,
 NumericVector psnmin,NumericVector psnopt,NumericVector psnmax,
 NumericVector tmin,NumericVector tmax,NumericVector co2,
 NumericVector q10,IntegerVector doy,NumericVector latitude,
 NumericVector water,NumericVector rooted_depth_mm,int imax) {
 int n=foliage.size();
 if(lai.size()!=n || frad_mean.size()!=n || pressure_head.size()!=n ||
 age.size()!=n || longevity.size()!=n || psn_age_red.size()!=n ||
 h3.size()!=n || h4.size()!=n || fol_n.size()!=n || amax_a.size()!=n ||
 amax_b.size()!=n || dvpd1.size()!=n || dvpd2.size()!=n ||
 psnmin.size()!=n || psnopt.size()!=n || psnmax.size()!=n ||
 tmin.size()!=n || tmax.size()!=n || co2.size()!=n || q10.size()!=n ||
 doy.size()!=n || latitude.size()!=n || water.size()!=n ||
 rooted_depth_mm.size()!=n) stop("02K vectors must have equal lengths: no recycling");
 NumericVector net(n),folresp(n),gross(n),transp(n),ftpsn(n),ftrespday(n),
    dvpd(n),fwater(n),fage(n),jh2o(n);
 for(int i=0;i<n;++i) {
   auto x=pnet401_legacy9022::first_may_psn((float)foliage[i],(float)lai[i],
     (float)frad_mean[i],(float)pressure_head[i],age[i],longevity[i],
     (float)psn_age_red[i],(float)h3[i],(float)h4[i],
     (float)fol_n[i],(float)amax_a[i],(float)amax_b[i],
     (float)dvpd1[i],(float)dvpd2[i],(float)psnmin[i],
     (float)psnopt[i],(float)psnmax[i],(float)tmin[i],
     (float)tmax[i],(float)co2[i],(float)q10[i],doy[i],
     latitude[i],(float)water[i],(float)rooted_depth_mm[i],imax);
   net[i]=x.net_psn;folresp[i]=x.fol_resp;gross[i]=x.gross_psn;
   transp[i]=x.transpiration;ftpsn[i]=x.ftpsn;ftrespday[i]=x.ftresp_day;
   dvpd[i]=x.dvpd;fwater[i]=x.fwater;fage[i]=x.fage;jh2o[i]=x.jh2o;
 }
 return DataFrame::create(_["net_psn"]=net,_["fol_resp"]=folresp,
   _["gross_psn"]=gross,_["transpiration"]=transp,
   _["ftemp_psn"]=ftpsn,_["ftemp_resp_day"]=ftrespday,
   _["dvpd_factor"]=dvpd,_["fwater"]=fwater,
   _["fage"]=fage,_["jh2o"]=jh2o);
}

// ----- Lot 02L: Saxton-Rawls soil pressure and explicit canopy PAR sequence -----
#include "legacy9022/pnet401_soil_canopy_02l.h"

// [[Rcpp::export]]
DataFrame pnet401_soil_properties_cpp(NumericVector sand,NumericVector clay,
    NumericVector pct_om,NumericVector dens_factor,NumericVector gravel) {
  const int n=sand.size();
  if(n==0 || clay.size()!=n || pct_om.size()!=n || dens_factor.size()!=n || gravel.size()!=n)
    stop("02L soil property vectors must have equal nonzero length");
  NumericVector a(n),b(n),porosity(n),fc(n),wp(n);
  for(int i=0;i<n;++i) {
    auto z=pnet401_legacy9022::soil_properties_401((float)sand[i],(float)clay[i],
           (float)pct_om[i],(float)dens_factor[i],(float)gravel[i]);
    a[i]=z.tensionA;b[i]=z.tensionB;porosity[i]=z.porosity;
    fc[i]=z.fieldcap;wp[i]=z.wiltpoint;
  }
  return DataFrame::create(_["tensionA"]=a,_["tensionB"]=b,
    _["porosity"]=porosity,_["fieldcap"]=fc,_["wiltpoint"]=wp);
}

// [[Rcpp::export]]
NumericVector pnet401_pressure_head_cpp(NumericVector water,
   NumericVector sand,NumericVector clay,NumericVector pct_om,
   NumericVector dens_factor,NumericVector gravel) {
  const int n=water.size();
  if(n==0 || sand.size()!=n || clay.size()!=n || pct_om.size()!=n ||
     dens_factor.size()!=n || gravel.size()!=n)
    stop("02L pressure vectors must have equal nonzero length");
  NumericVector pressure(n);
  for(int i=0;i<n;++i) {
    auto soil=pnet401_legacy9022::soil_properties_401((float)sand[i],(float)clay[i],
        (float)pct_om[i],(float)dens_factor[i],(float)gravel[i]);
    pressure[i]=pnet401_legacy9022::pressure_head_401((float)water[i],soil);
  }
  return pressure;
}

// [[Rcpp::export]]
DataFrame pnet401_canopy_sequence_cpp(double par0,double co2,
   NumericVector lai,NumericVector extinction,NumericVector halfsat,
   NumericVector co2_effect,IntegerVector order) {
  const int n=lai.size();
  if(n==0 || n>100000 || extinction.size()!=n || halfsat.size()!=n ||
     co2_effect.size()!=n || order.size()!=n)
     stop("02L canopy input dimensions inconsistent");
  std::vector<float> l(n),k(n),h(n),c(n);std::vector<int> ord(n);
  for(int i=0;i<n;++i){l[i]=(float)lai[i];k[i]=(float)extinction[i];
     h[i]=(float)halfsat[i];c[i]=(float)co2_effect[i];ord[i]=order[i]-1;}
  auto result=pnet401_legacy9022::canopy_sequence_401((float)par0,(float)co2,l,k,h,c,ord);
  NumericVector p_in(n),p_out(n),f_rad(n),adj(n);
  for(int i=0;i<n;++i){p_in[i]=result.par_in[i];p_out[i]=result.par_out[i];
     f_rad[i]=result.frad[i];adj[i]=result.adjusted_halfsat[i];}
  return DataFrame::create(_["order"]=order,_["par_in"]=p_in,
    _["par_out"]=p_out,_["frad"]=f_rad,_["adj_half_sat"]=adj);
}

// [[Rcpp::export]]
DataFrame pnet401_rain_subcanopy_cpp(NumericVector water,NumericVector event_mm,
    IntegerVector events,NumericVector root_mm,NumericVector frost_free_prop,
    NumericVector porosity,NumericVector fieldcap,NumericVector leakage_frac,
    NumericVector capture_capacity,NumericVector surface_water) {
  const int n=water.size();
  if(n==0 || event_mm.size()!=n || events.size()!=n || root_mm.size()!=n ||
    frost_free_prop.size()!=n || porosity.size()!=n || fieldcap.size()!=n ||
    leakage_frac.size()!=n || capture_capacity.size()!=n || surface_water.size()!=n)
    stop("02L rainfall vectors must have equal nonzero length");
  NumericVector water_new(n),surface_new(n),runoff(n),leakage(n),infiltration(n);
  for(int i=0;i<n;++i) {
    auto x=pnet401_legacy9022::cohort_rain_401((float)water[i],(float)event_mm[i],events[i],
      (float)root_mm[i],(float)frost_free_prop[i],(float)porosity[i],
      (float)fieldcap[i],(float)leakage_frac[i],(float)capture_capacity[i],
      (float)surface_water[i]);
    water_new[i]=x.water;surface_new[i]=x.surface;runoff[i]=x.runoff;
    leakage[i]=x.leakage;infiltration[i]=x.infiltration;
  }
  return DataFrame::create(_["water_end"]=water_new,_ ["surface_end"]=surface_new,
       _["runoff"]=runoff,_["leakage"]=leakage,_["infiltration"]=infiltration);
}

// ----- Lot 02M: deterministic subcanopy hydrology + transpiration cap -----
#include "legacy9022/pnet401_hydro_sequence_02m.h"

// [[Rcpp::export]]
List pnet401_hydro_sequence_cpp(double water_initial, double surface_initial,
   double rooting_depth_mm,double frost_free_prop,double porosity,
   double fieldcap,double leakage_frac,double runoff_capture,
   NumericVector rain_mm_per_event, IntegerVector rain_event_count,
   NumericVector melt_mm, NumericVector gross_psn_potential,
   NumericVector folresp,NumericVector jco2_over_jh2o,
   LogicalVector leaf_on,IntegerVector order) {
 const int n=rain_mm_per_event.size();
 if(n<1||n>100000||rain_event_count.size()!=n||melt_mm.size()!=n||
    gross_psn_potential.size()!=n||folresp.size()!=n||
    jco2_over_jh2o.size()!=n||leaf_on.size()!=n||order.size()!=n)
   stop("02M sublayer input lengths must match");
 std::vector<pnet401_legacy9022::HydroSubstep401> x(n);
 std::vector<int> ord(n);
 for(int i=0;i<n;++i){
  if(rain_event_count[i]==NA_INTEGER || leaf_on[i]==NA_LOGICAL ||
     order[i]==NA_INTEGER)stop("02M missing integer/flag");
  x[i]={static_cast<float>(rain_mm_per_event[i]),
    static_cast<float>(melt_mm[i]),static_cast<float>(gross_psn_potential[i]),
    static_cast<float>(folresp[i]),static_cast<float>(jco2_over_jh2o[i]),
    rain_event_count[i],static_cast<bool>(leaf_on[i])};
  ord[i]=order[i]-1;
 }
 auto result=pnet401_legacy9022::hydro_sequence_401(
  {static_cast<float>(water_initial),static_cast<float>(surface_initial),0,0,0},
  static_cast<float>(rooting_depth_mm),static_cast<float>(frost_free_prop),
  static_cast<float>(porosity),static_cast<float>(fieldcap),
  static_cast<float>(leakage_frac),static_cast<float>(runoff_capture),x,ord);
 NumericVector before(n),after(n),surface(n),runoff(n),leak(n),transp(n),
   gross(n),net(n),available(n);
 LogicalVector capped(n);
 for(int i=0;i<n;++i){
  before[i]=result.water_before[i];after[i]=result.water_after[i];
  surface[i]=result.surface_after[i];runoff[i]=result.runoff_step[i];
  leak[i]=result.leakage_step[i];transp[i]=result.transp_step[i];
  gross[i]=result.gross_step[i];net[i]=result.net_step[i];
  available[i]=result.water_available_mm[i];capped[i]=result.capped[i]!=0;
 }
 return List::create(_["layers"]=DataFrame::create(
  _["sublayer_index"]=order,_ ["water_before"]=before,
  _["water_after"]=after,_ ["surface_after"]=surface,
  _["runoff"]=runoff,_ ["leakage"]=leak,
  _["water_available_mm"]=available,_ ["transpiration"]=transp,
  _["gross_psn"]=gross,_ ["net_psn"]=net,_ ["capped"]=capped),
  _["water_end"]=result.last.water,_ ["surface_end"]=result.last.surface,
  _["runoff_total"]=result.last.runoff,
  _["leakage_total"]=result.last.leakage,
  _["transpiration_total"]=result.last.transp);
}

// ----- Lot 02N: independently computed snow/rain, PET, conditional evaporation -----
#include "legacy9022/pnet401_snow_pet_02n.h"

// [[Rcpp::export]]
DataFrame pnet401_snow_rain_series_cpp(NumericVector tave,NumericVector precipitation,
  IntegerVector month,NumericVector canopy_lai,double initial_snowpack,
  double sublim_frac,double prec_int_const,double prec_loss_frac,int precip_events) {
 int n=tave.size();
 if(n<1||n>1000000||precipitation.size()!=n||month.size()!=n||canopy_lai.size()!=n)
  stop("02N input lengths must match; no recycling");
 NumericVector before(n),after(n),fraction(n),newsnow(n),added(n),sublimed(n),
  melt(n),rain(n),intercept(n),loss(n),available(n),per_event(n);
 float pack=static_cast<float>(initial_snowpack);
 for(int i=0;i<n;++i){
  if(month[i]==NA_INTEGER)stop("02N missing month");
  if(i>0 && month[i]!=(month[i-1]%12)+1)stop("02N nonconsecutive months");
  auto x=pnet401_legacy9022::snow_rain_401(pack,static_cast<float>(tave[i]),
     static_cast<float>(precipitation[i]),month[i],static_cast<float>(sublim_frac),
     static_cast<float>(prec_int_const),static_cast<float>(canopy_lai[i]),
     static_cast<float>(prec_loss_frac),precip_events);
  before[i]=x.snow_before; after[i]=x.snow_after;
  fraction[i]=x.snow_fraction;newsnow[i]=x.snow_new;
  added[i]=x.snow_added;sublimed[i]=x.snow_sublimed;
  melt[i]=x.melt;rain[i]=x.rain;intercept[i]=x.intercepted;
  loss[i]=x.rain_loss;available[i]=x.rain_available;
  per_event[i]=x.event_rain;pack=x.snow_after;
 }
 return DataFrame::create(_["month"]=month,_ ["snow_before"]=before,
   _["snow_after"]=after,_["snow_fraction"]=fraction,
   _["snow_new"]=newsnow,_ ["snow_added"]=added,
   _["snow_sublimed"]=sublimed,_ ["snowmelt"]=melt,
   _["rain"]=rain,_ ["interception"]=intercept,
   _["precip_loss"]=loss,_ ["rain_available"]=available,
   _["rain_per_event"]=per_event);
}

// [[Rcpp::export]]
NumericVector pnet401_pet_cpp(NumericVector subcanopy_par,NumericVector tday) {
 const int n=subcanopy_par.size();
 if(n<1||n>1000000||tday.size()!=n)stop("02N PET vectors have unequal sizes");
 NumericVector pet(n);
 for(int i=0;i<n;++i)
  pet[i]=pnet401_legacy9022::potential_evap_401(subcanopy_par[i],tday[i]);
 return pet;
}

// [[Rcpp::export]]
DataFrame pnet401_evaporation_cpp(NumericVector water,NumericVector rooting_depth,
 NumericVector frost_free,NumericVector pet,NumericVector transpiration,
 double sand,double clay,double organic_matter,double density_factor,double gravel) {
 const int n=water.size();
 if(n<1||n>1000000||rooting_depth.size()!=n||frost_free.size()!=n||
    pet.size()!=n||transpiration.size()!=n)
    stop("02N evaporation lengths inconsistent");
 auto soil=pnet401_legacy9022::soil_properties_401(static_cast<float>(sand),
   static_cast<float>(clay),static_cast<float>(organic_matter),
   static_cast<float>(density_factor),static_cast<float>(gravel));
 NumericVector before(n),delivery(n),aet(n),evap(n),after(n),ph(n),critical(n);
 for(int i=0;i<n;++i){
  auto x=pnet401_legacy9022::evaporate_401(static_cast<float>(water[i]),
   static_cast<float>(rooting_depth[i]),static_cast<float>(frost_free[i]),
   static_cast<float>(pet[i]),static_cast<float>(transpiration[i]),soil);
  before[i]=x.water_before;delivery[i]=x.delivery;aet[i]=x.aet;
  evap[i]=x.evaporation;after[i]=x.water_after;
  ph[i]=x.pressure_head;critical[i]=x.critical_ph;
 }
 return DataFrame::create(_["water_before"]=before,
    _["pet"]=pet,_["delivery"]=delivery,_["aet"]=aet,
    _["evaporation"]=evap,_ ["water_after"]=after,
    _["pressure_head"]=ph,_ ["critical_pressure"]=critical);
}

// [[Rcpp::export]]
IntegerVector pnet401_rain_event_counts_cpp(int sublayers,IntegerVector draws) {
 std::vector<int> input(draws.size());
 for(int i=0;i<draws.size();++i){
  if(draws[i]==NA_INTEGER)stop("02N NA event draw");
  input[i]=draws[i];
 }
 auto out=pnet401_legacy9022::event_counts_401(sublayers,input);
 return wrap(out);
}

// [[Rcpp::export]]
IntegerVector pnet401_shuffle_bin_cpp(IntegerVector bin,IntegerVector draw_indices) {
 if(bin.size()!=draw_indices.size())stop("02N indices unequal bin length");
 std::vector<int> items(bin.size()), draws(draw_indices.size());
 for(int i=0;i<bin.size();++i){
  if(bin[i]==NA_INTEGER||draw_indices[i]==NA_INTEGER)stop("02N NA shuffle input");
  items[i]=bin[i];draws[i]=draw_indices[i]-1; // R interface 1-based
 }
 return wrap(pnet401_legacy9022::shuffle_bin_401(items,draws));
}

// ----- Lot 02O: exact C# ordering of discrete calls, given raw uniform stream -----
#include "legacy9022/pnet401_rng_trace_02o.h"

// [[Rcpp::export]]
List pnet401_rng_order_trace_cpp(List bins, NumericVector raw_uniforms,
    int precip_events, int first_raw_cursor=1) {
 const int nb=bins.size();
 if(nb<1 || nb>1000000) stop("02O bins cannot be empty");
 std::vector<std::vector<int>> bb(static_cast<size_t>(nb));
 for(int b=0;b<nb;++b){
   IntegerVector x=bins[b];
   bb[static_cast<size_t>(b)].reserve(static_cast<size_t>(x.size()));
   for(int j=0;j<x.size();++j){
     if(x[j]==NA_INTEGER || x[j]<1)
       stop("02O expected positive 1-based cohort positions without NA");
     bb[static_cast<size_t>(b)].push_back(x[j]-1);
   }
 }
 std::vector<double> u(raw_uniforms.begin(),raw_uniforms.end());
 const auto v=pnet401_legacy9022::replay_order_precip_401(bb,precip_events,u,first_raw_cursor);
 const int n=v.cohort_order.size(),nr=v.ledger.size();
 IntegerVector cohort(n),bin(n),visit(n),event_per_visit(n),event_by_cohort(n);
 for(int i=0;i<n;++i){
   cohort[i]=v.cohort_order[static_cast<size_t>(i)]+1;
   bin[i]=v.bin_order[static_cast<size_t>(i)]+1;
   visit[i]=i+1;
   event_per_visit[i]=v.events_per_sublayer[static_cast<size_t>(i)];
   event_by_cohort[i]=v.events_by_cohort[static_cast<size_t>(i)];
 }
 CharacterVector phase(nr);
 IntegerVector draw_call(nr),bin_label(nr),raw_first(nr),lower(nr),upper(nr),picked(nr);
 NumericVector discarded(nr),used(nr);
 for(int i=0;i<nr;++i){
   const auto& z=v.ledger[static_cast<size_t>(i)];
   phase[i]=z.phase;
   draw_call[i]=z.call_index;
   bin_label[i]=z.bin<0?NA_INTEGER:z.bin+1;
   raw_first[i]=z.raw_position_first;
   lower[i]=z.min_inclusive;upper[i]=z.max_inclusive;
   discarded[i]=z.unused_u;used[i]=z.used_u;picked[i]=z.result;
 }
 return List::create(
   _["visitation"]=DataFrame::create(_["visit"]=visit,
      _["bin"]=bin,_ ["cohort_position"]=cohort,
      _["rain_event_count"]=event_per_visit),
   _["events_by_cohort"]=event_by_cohort,
   _["rain_assignments"]=wrap(v.rain_draws),
   _["draw_ledger"]=DataFrame::create(_["call"]=draw_call,
       _["stage"]=phase,_ ["bin"]=bin_label,
       _["first_raw_position"]=raw_first,
       _["min"]=lower,_ ["max"]=upper,
       _["discarded_u"]=discarded,_ ["used_u"]=used,
       _["integer_result"]=picked),
   _["first_raw_cursor"]=v.first_raw_cursor,
   _["next_raw_cursor"]=v.next_raw_cursor,
   _["raw_uniforms_consumed"]=v.next_raw_cursor-v.first_raw_cursor,
   _["discrete_calls"]=nr);
}


// ----- Lot 02P: candidate MT19937 seeded stream, not LANDIS-II parity -----
#include "legacy9022/pnet401_rng_mt_candidate_02p.h"
// [[Rcpp::export]]
List pnet401_mt19937_candidate_cpp(double seed, int n,
                                    Nullable<CharacterVector> state=R_NilValue) {
  std::string saved;
  if(state.isNotNull()) {
    CharacterVector ss(state);
    if(ss.size()!=1 || ss[0]==NA_STRING)
      stop("02P state must be a single nonmissing string");
    saved=as<std::string>(ss[0]);
    if(saved.empty())stop("02P empty checkpoint state is not permitted");
  }
  const auto v=pnet401_legacy9022::mt_probe401(seed,n,saved);
  return List::create(_["uint32_values"]=wrap(v.uint32_values),
      _["candidate_uniforms"]=wrap(v.uniforms),
      _["checkpoint"]=v.end_state,
      _["n_draws"]=n,
      _["source"]="std::mt19937 (candidate, unvalidated against Troschuetz 4.3.0)",
      _["normalization"]="uint32 / 2^32 (hypothesis only)",
      _["landis_ii_parity"]=false);
}


// ----- Lot 02R: targeted Troschuetz 4.3.0 NextDouble parity hypothesis -----
#include "legacy9022/pnet401_rng_troschuetz_02r.h"
// [[Rcpp::export]]
List pnet401_mt19937_troschuetz_cpp(double seed, int n,
                                   Nullable<CharacterVector> state=R_NilValue) {
  std::string saved;
  if (state.isNotNull()) {
    CharacterVector s(state);
    if(s.size()!=1 || s[0]==NA_STRING)
       stop("02R checkpoint must be one nonmissing string");
    saved=as<std::string>(s[0]);
    if(saved.empty()) stop("02R empty checkpoint rejected");
  }
  const auto v=pnet401_legacy9022::mt_troschuetz_probe401(seed,n,saved);
  return List::create(
    _["uint32_values"]=wrap(v.uint32_values),
    _["nextdouble"]=wrap(v.nextdouble),
    _["discarded_low_bit"]=wrap(v.removed_low_bit),
    _["checkpoint"]=v.end_state,
    _["n_draws"]=n,
    _["conversion"]="(uint32 >> 1) / 2^31",
    _["fresh_generator_verified_against_dotnet"]=false,
    _["global_landis_ii_rng_aligned"]=false
  );
}

// ----- Lot 02W: integrated, stateful first 4 leafless months of one cohort -----
#include "legacy9022/pnet401_spinup_02w.h"

// [[Rcpp::export]]
List pnet401_spinup_first_winter_cpp(
 IntegerVector month,IntegerVector doy,NumericVector tmin,NumericVector tmax,
 NumericVector prec,NumericVector par0,double seed,double initial_rng_cursor,
 double latitude,double initial_nsc,double woody_root_biomass,
 double q10,double psn_min,double psn_opt,double psn_max,
 double maintenance_rate, double sand,double clay,double organic_matter,
 double density_factor,double gravel,double rooting_depth_mm,
 double snow_sublim_fraction,double prec_interception,
 double precip_loss_fraction,int precipitation_events,int imax) {
 const int n=month.size();
 if(n!=4||doy.size()!=n||tmin.size()!=n||tmax.size()!=n||
    prec.size()!=n||par0.size()!=n) stop("02W requires exactly four equal-length monthly vectors");
 if(!R_finite(seed)||seed<0||seed>4294967295.0||std::floor(seed)!=seed||
    !R_finite(initial_rng_cursor)||initial_rng_cursor<0||
    std::floor(initial_rng_cursor)!=initial_rng_cursor)
   stop("02W requires integer uint32 seed and nonnegative integer RNG cursor");
 std::vector<pnet401_legacy9022::WinterInput401> w;w.reserve(n);
 for(int i=0;i<n;++i){
  if(month[i]==NA_INTEGER||doy[i]==NA_INTEGER) stop("02W month/doy missing");
  w.push_back({month[i],doy[i],(float)tmin[i],(float)tmax[i],
               (float)prec[i],(float)par0[i]});
 }
 auto soil=pnet401_legacy9022::soil_properties_401((float)sand,(float)clay,
    (float)organic_matter,(float)density_factor,(float)gravel);
 auto r=pnet401_legacy9022::first_leafless_winter_401(w,(uint32_t)seed,
     (uint64_t)initial_rng_cursor,(float)latitude,(float)initial_nsc,
     (float)woody_root_biomass,(float)q10,(float)psn_min,
     (float)psn_opt,(float)psn_max,(float)maintenance_rate,
     soil.fieldcap,soil,(float)rooting_depth_mm,(float)snow_sublim_fraction,
     (float)prec_interception,(float)precip_loss_fraction,
     precipitation_events,imax);
 int nn=(int)r.months.size();
 IntegerVector mo(nn),events(nn);
 NumericVector cnt(nn),sn(nn),water(nn),pet(nn),evap(nn),leak(nn),runoff(nn),
                maint(nn),nsc(nn),par(nn);
 for(int k=0;k<nn;++k){
   auto& x=r.months[(size_t)k];mo[k]=x.month;cnt[k]=(double)x.rng_count;
   sn[k]=x.snow;water[k]=x.water;pet[k]=x.pet;evap[k]=x.evap;
   leak[k]=x.leak;runoff[k]=x.runoff;maint[k]=x.maint;
   nsc[k]=x.nsc;par[k]=x.par_out;events[k]=x.n_rain_events;
 }
 DataFrame monthly=DataFrame::create(_["month"]=mo,_["rng_counter"]=cnt,
   _["snowpack"]=sn,_["soil_water"]=water,_["PET"]=pet,
   _["evaporation"]=evap,_["leakage"]=leak,_["runoff"]=runoff,
   _["maintenance"]=maint,_["NSC"]=nsc,
   _["subcanopy_PAR"]=par,_["precip_events"]=events);
 return List::create(_["monthly"]=monthly,
   _["shuffle_zero_based"]=wrap(r.shuffle),
   _["nextdouble"]=wrap(r.rng_first_months),
   _["initial_rng_cursor"]=initial_rng_cursor,
   _["final_rng_cursor"]=(double)r.final_rng_counter,
   _["final_water"]=(double)r.final_state.water,
   _["final_snow"]=(double)r.final_state.snow,
   _["final_nsc"]=(double)r.final_state.nsc);
}


// ----- Lot 02X: continuous Jan-May, active first leaf flush from inherited state -----
#include "legacy9022/pnet401_spinup_02x.h"
// [[Rcpp::export]]
List pnet401_spinup_first_spring_cpp(
 IntegerVector month,IntegerVector doy,NumericVector tmin,NumericVector tmax,
 NumericVector prec,NumericVector par0,double seed,double initial_rng_cursor,
 double latitude,double initial_nsc,double woody_root_biomass,double q10,
 double psn_min,double psn_opt,double psn_max,double maintenance_rate,
 double sand,double clay,double organic_matter,double density_factor,
 double gravel,double rooting_depth_mm,double snow_sublim_fraction,
 double prec_interception,double precip_loss_fraction,
 double leakage_fraction,int precipitation_events,
 int imax,double co2,double frac_fol,double fr_active_wood,
 double cfrac_biomass,double slwmax,double slwdel,double halfsat,
 double co2_halfsat_effect,double extinction,double fol_n,
 double amax_a,double amax_b,double dvpd1,double dvpd2,double h3,double h4,
 double psn_age_red,double leaf_on_min_t,int age,int longevity){
 const int n=month.size();
 if(n!=5||doy.size()!=n||tmin.size()!=n||tmax.size()!=n||
    prec.size()!=n||par0.size()!=n)
    stop("02X requires exactly five equal-length monthly vectors");
 if(!R_finite(seed)||seed<0||seed>4294967295.0||std::floor(seed)!=seed||
    !R_finite(initial_rng_cursor)||initial_rng_cursor<0||
    std::floor(initial_rng_cursor)!=initial_rng_cursor)
    stop("02X requires unsigned integer seed and integral RNG offset");
 std::vector<pnet401_legacy9022::WinterInput401> wx;wx.reserve(5);
 for(int i=0;i<5;++i){
   if(month[i]==NA_INTEGER||doy[i]==NA_INTEGER)stop("02X NA month/day");
   wx.push_back({month[i],doy[i],(float)tmin[i],(float)tmax[i],
     (float)prec[i],(float)par0[i]});
 }
 auto soil=pnet401_legacy9022::soil_properties_401((float)sand,(float)clay,
      (float)organic_matter,(float)density_factor,(float)gravel);
 pnet401_legacy9022::SpringInputs401 sp={(float)co2,(float)frac_fol,(float)fr_active_wood,
      (float)cfrac_biomass,(float)slwmax,(float)slwdel,(float)halfsat,
      (float)co2_halfsat_effect,(float)extinction,(float)fol_n,
      (float)amax_a,(float)amax_b,(float)dvpd1,(float)dvpd2,
      (float)h3,(float)h4,(float)psn_age_red,(float)leaf_on_min_t,
      age,longevity};
 auto r=pnet401_legacy9022::first_spring_401(wx,(uint32_t)seed,(uint64_t)initial_rng_cursor,
     (float)latitude,(float)initial_nsc,(float)woody_root_biomass,(float)q10,
     (float)psn_min,(float)psn_opt,(float)psn_max,(float)maintenance_rate,
     soil,(float)rooting_depth_mm,(float)snow_sublim_fraction,
     (float)prec_interception,(float)precip_loss_fraction,
     (float)leakage_fraction,precipitation_events,imax,sp);
 NumericVector rng_counter(5),water(5),snow(5),pet(5),evap(5),
   runoff(5),leak(5),nsc(5),par(5),maintenance(5),fol(5),lai(5),
   frad(5),net(5),gross(5),folresp(5),transp(5);
 IntegerVector mo(5),n_events(5);
 for(int i=0;i<4;++i){
   const auto& x=r.winter.months[(size_t)i];
   mo[i]=x.month;rng_counter[i]=(double)x.rng_count;
   water[i]=x.water;snow[i]=x.snow;pet[i]=x.pet;evap[i]=x.evap;
   runoff[i]=x.runoff;leak[i]=x.leak;nsc[i]=x.nsc;
   par[i]=x.par_out;maintenance[i]=x.maint;
   fol[i]=0;lai[i]=0;frad[i]=NA_REAL;
   net[i]=0;gross[i]=0;folresp[i]=0;transp[i]=0;
   n_events[i]=x.n_rain_events;
 }
 const auto& x=r.may;
 mo[4]=5;rng_counter[4]=(double)x.rng_counter;
 water[4]=x.soil_water;snow[4]=x.snow;pet[4]=x.pet;
 evap[4]=x.evaporation;runoff[4]=x.runoff;leak[4]=x.leakage;
 nsc[4]=x.nsc;par[4]=x.par_out;maintenance[4]=x.maintenance;
 fol[4]=x.foliage;lai[4]=x.lai;frad[4]=x.frad;
 net[4]=x.net_psn;gross[4]=x.gross_psn;folresp[4]=x.fol_resp;
 transp[4]=x.transpiration;n_events[4]=precipitation_events;
 auto monthly=DataFrame::create(_["month"]=mo,_ ["rng_counter"]=rng_counter,
   _["snowpack"]=snow,_ ["soil_water"]=water,_ ["PET"]=pet,
   _["evaporation"]=evap,_ ["leakage"]=leak,_ ["runoff"]=runoff,
   _["maintenance"]=maintenance,_ ["NSC"]=nsc,
   _["subcanopy_PAR"]=par,_ ["precip_events"]=n_events,
   _["foliage"]=fol,_ ["LAI"]=lai,_ ["fRad"]=frad,
   _["net_psn"]=net,_ ["gross_psn"]=gross,
   _["fol_resp"]=folresp,_ ["transpiration"]=transp);
 return List::create(_["monthly"]=monthly,
   _["nextdouble"]=wrap(r.all_uniforms),
   _["shuffle_zero_based"]=wrap(r.winter.shuffle),
   _["rain_events_may"]=wrap(x.rain_events_by_visit),
   _["layer_water_may"]=wrap(x.layer_water),
   _["layer_frad_may"]=wrap(x.layer_frad),
   _["layer_net_may"]=wrap(x.layer_net),
   _["layer_transp_may"]=wrap(x.layer_transp),
   _["initial_rng_cursor"]=initial_rng_cursor,
   _["final_rng_cursor"]=(double)x.rng_counter,
   _["final_water"]=(double)r.final_state.water,
   _["final_snow"]=(double)r.final_state.snow,
   _["final_nsc"]=(double)r.final_state.nsc);
}

// ----- Lot 02Y: Jan-Sep 1651, continuous single-cohort summer trajectory -----
#include "legacy9022/pnet401_spinup_02y.h"
// [[Rcpp::export]]
List pnet401_spinup_first_summer_cpp(
 IntegerVector month,IntegerVector doy,NumericVector tmin,NumericVector tmax,
 NumericVector prec,NumericVector par0,double seed,double initial_rng_cursor,
 double latitude,double initial_nsc,double woody_root_biomass,double q10,
 double psn_min,double psn_opt,double psn_max,double maintenance_rate,
 double sand,double clay,double organic_matter,double density_factor,
 double gravel,double rooting_depth_mm,double snow_sublim_fraction,
 double prec_interception,double precip_loss_fraction,
 double leakage_fraction,int precipitation_events,
 int imax,double co2,double frac_fol,double fr_active_wood,
 double cfrac_biomass,double slwmax,double slwdel,double halfsat,
 double co2_halfsat_effect,double extinction,double fol_n,
 double amax_a,double amax_b,double dvpd1,double dvpd2,double h3,double h4,
 double psn_age_red,double leaf_on_min_t,int age,int longevity){
 const int n=month.size();
 if(n!=9||doy.size()!=n||tmin.size()!=n||tmax.size()!=n||
    prec.size()!=n||par0.size()!=n)
   stop("02Y requires exactly 9 complete monthly vectors Jan-Sep");
 if(!R_finite(seed)||seed<0||seed>4294967295.||std::floor(seed)!=seed||
    !R_finite(initial_rng_cursor)||initial_rng_cursor<0||
    std::floor(initial_rng_cursor)!=initial_rng_cursor)
   stop("02Y requires valid integer seed and observed integer RNG offset");
 std::vector<pnet401_legacy9022::WinterInput401> wx;wx.reserve(9);
 for(int i=0;i<9;++i){
   if(month[i]==NA_INTEGER||doy[i]==NA_INTEGER)
     stop("02Y missing calendar value");
   wx.push_back({month[i],doy[i],(float)tmin[i],(float)tmax[i],
      (float)prec[i],(float)par0[i]});
 }
 auto soil=pnet401_legacy9022::soil_properties_401((float)sand,(float)clay,
       (float)organic_matter,(float)density_factor,(float)gravel);
 pnet401_legacy9022::SpringInputs401 sp={(float)co2,(float)frac_fol,(float)fr_active_wood,
      (float)cfrac_biomass,(float)slwmax,(float)slwdel,(float)halfsat,
      (float)co2_halfsat_effect,(float)extinction,(float)fol_n,
      (float)amax_a,(float)amax_b,(float)dvpd1,(float)dvpd2,
      (float)h3,(float)h4,(float)psn_age_red,(float)leaf_on_min_t,
      age,longevity};
 auto r=pnet401_legacy9022::first_summer_401(wx,(uint32_t)seed,(uint64_t)initial_rng_cursor,
      (float)latitude,(float)initial_nsc,(float)woody_root_biomass,
      (float)q10,(float)psn_min,(float)psn_opt,(float)psn_max,
      (float)maintenance_rate,soil,(float)rooting_depth_mm,
      (float)snow_sublim_fraction,(float)prec_interception,
      (float)precip_loss_fraction,(float)leakage_fraction,
      precipitation_events,imax,sp);
 IntegerVector mo(n),n_events(n);
 NumericVector counter(n),water(n),snow(n),pet(n),evap(n),runoff(n),
     leak(n),nsc(n),par(n),maint(n),fol(n),lai(n),frad(n),net(n),
     gross(n),folresp(n),transp(n),interception(n);
 for(int i=0;i<4;++i){
    auto const& x=r.spring.winter.months[(size_t)i];
    mo[i]=x.month;counter[i]=(double)x.rng_count;
    water[i]=x.water;snow[i]=x.snow;pet[i]=x.pet;evap[i]=x.evap;
    runoff[i]=x.runoff;leak[i]=x.leak;nsc[i]=x.nsc;
    par[i]=x.par_out;maint[i]=x.maint;fol[i]=0.;lai[i]=0.;
    frad[i]=NA_REAL;net[i]=0.;gross[i]=0.;folresp[i]=0.;transp[i]=0.;
    interception[i]=0.;n_events[i]=x.n_rain_events;
 }
 auto fill_active=[&](int i, pnet401_legacy9022::SpringMonth401 const& x,
                      float intercepted){
    mo[i]=i+1;counter[i]=(double)x.rng_counter;
    water[i]=x.soil_water;snow[i]=x.snow;pet[i]=x.pet;
    evap[i]=x.evaporation;runoff[i]=x.runoff;leak[i]=x.leakage;
    nsc[i]=x.nsc;par[i]=x.par_out;maint[i]=x.maintenance;
    fol[i]=x.foliage;lai[i]=x.lai;frad[i]=x.frad;
    net[i]=x.net_psn;gross[i]=x.gross_psn;folresp[i]=x.fol_resp;
    transp[i]=x.transpiration;interception[i]=intercepted;
    n_events[i]=precipitation_events;
 };
 fill_active(4,r.spring.may,0.f);
 for(int i=5;i<9;++i)
    fill_active(i,r.summer[(size_t)i-5],r.summer_interception[(size_t)i-5]);
 auto monthly=DataFrame::create(_["month"]=mo,_["rng_counter"]=counter,
    _["snowpack"]=snow,_["soil_water"]=water,_["PET"]=pet,
    _["evaporation"]=evap,_["leakage"]=leak,_["runoff"]=runoff,
    _["maintenance"]=maint,_["NSC"]=nsc,
    _["subcanopy_PAR"]=par,_["precip_events"]=n_events,
    _["foliage"]=fol,_["LAI"]=lai,_["fRad"]=frad,
    _["net_psn"]=net,_["gross_psn"]=gross,
    _["fol_resp"]=folresp,_["transpiration"]=transp,
    _["interception"]=interception);
 List events=List::create(
   wrap(r.summer[0].rain_events_by_visit),wrap(r.summer[1].rain_events_by_visit),
   wrap(r.summer[2].rain_events_by_visit),wrap(r.summer[3].rain_events_by_visit));
 return List::create(_["monthly"]=monthly,
   _["nextdouble"]=wrap(r.all_uniforms),
   _["rain_events_summer"]=events,
   _["rain_events_may"]=wrap(r.spring.may.rain_events_by_visit),
   _["shuffle_zero_based"]=wrap(r.spring.winter.shuffle),
   _["initial_rng_cursor"]=initial_rng_cursor,
   _["final_rng_cursor"]=(double)r.final_rng_counter,
   _["final_nsc"]=(double)r.final_nsc,
   _["final_water"]=(double)r.final_water,
   _["final_foliage"]=(double)r.final_foliage);
}

// ----- Lot 02Z: Jan-Dec 1651, leaf-off and annual woody biomass allocation -----
#include "legacy9022/pnet401_spinup_02z.h"
// [[Rcpp::export]]
List pnet401_spinup_first_annual_cpp(
 IntegerVector month,IntegerVector doy,NumericVector tmin,NumericVector tmax,
 NumericVector prec,NumericVector par0,double seed,double initial_rng_cursor,
 double latitude,double initial_nsc,double woody_root_biomass,double q10,
 double psn_min,double psn_opt,double psn_max,double maintenance_rate,
 double sand,double clay,double organic_matter,double density_factor,
 double gravel,double rooting_depth_mm,double snow_sublim_fraction,
 double prec_interception,double precip_loss_fraction,
 double leakage_fraction,int precipitation_events,
 int imax,double co2,double frac_fol,double fr_active_wood,
 double cfrac_biomass,double slwmax,double slwdel,double halfsat,
 double co2_halfsat_effect,double extinction,double fol_n,
 double amax_a,double amax_b,double dvpd1,double dvpd2,double h3,double h4,
 double psn_age_red,double leaf_on_min_t,int age,int longevity,
 double foliage_turnover,double root_turnover,double wood_turnover,
 double dnsc,double frac_below_g){
 const int n=month.size();
 if(n!=12||doy.size()!=n||tmin.size()!=n||tmax.size()!=n||
    prec.size()!=n||par0.size()!=n)
   stop("02Z requires exactly 12 complete monthly vectors Jan-Dec");
 if(!R_finite(seed)||seed<0||seed>4294967295.||std::floor(seed)!=seed||
    !R_finite(initial_rng_cursor)||initial_rng_cursor<0||
    std::floor(initial_rng_cursor)!=initial_rng_cursor)
   stop("02Z requires valid integer seed and observed integer RNG offset");
 std::vector<pnet401_legacy9022::WinterInput401> wx;wx.reserve(12);
 for(int i=0;i<12;++i){
   if(month[i]==NA_INTEGER||doy[i]==NA_INTEGER)
     stop("02Z missing calendar value");
   wx.push_back({month[i],doy[i],(float)tmin[i],(float)tmax[i],
      (float)prec[i],(float)par0[i]});
 }
 auto soil=pnet401_legacy9022::soil_properties_401((float)sand,(float)clay,
       (float)organic_matter,(float)density_factor,(float)gravel);
 pnet401_legacy9022::SpringInputs401 sp={(float)co2,(float)frac_fol,(float)fr_active_wood,
      (float)cfrac_biomass,(float)slwmax,(float)slwdel,(float)halfsat,
      (float)co2_halfsat_effect,(float)extinction,(float)fol_n,
      (float)amax_a,(float)amax_b,(float)dvpd1,(float)dvpd2,
      (float)h3,(float)h4,(float)psn_age_red,(float)leaf_on_min_t,
      age,longevity};
 auto r=pnet401_legacy9022::first_annual_401(wx,(uint32_t)seed,(uint64_t)initial_rng_cursor,
      (float)latitude,(float)initial_nsc,(float)woody_root_biomass,
      (float)q10,(float)psn_min,(float)psn_opt,(float)psn_max,
      (float)maintenance_rate,soil,(float)rooting_depth_mm,
      (float)snow_sublim_fraction,(float)prec_interception,
      (float)precip_loss_fraction,(float)leakage_fraction,
      precipitation_events,imax,sp,
      (float)foliage_turnover,(float)root_turnover,(float)wood_turnover,
      (float)dnsc,(float)frac_below_g);
 IntegerVector mo(n),n_events(n),age_out(n);
 NumericVector counter(n),water(n),snow(n),pet(n),evap(n),runoff(n),
     leak(n),nsc(n),par(n),maint(n),fol(n),lai(n),frad(n),net(n),
     gross(n),folresp(n),transp(n),interception(n),
   biomass_out(n),root_out(n),wood_out(n),leaf_litter(n),woody_senescence(n),
   annual_allocation(n);
 for(int i=0;i<4;++i){
    auto const& x=r.summer.spring.winter.months[(size_t)i];
    mo[i]=x.month;counter[i]=(double)x.rng_count;
    water[i]=x.water;snow[i]=x.snow;pet[i]=x.pet;evap[i]=x.evap;
    runoff[i]=x.runoff;leak[i]=x.leak;nsc[i]=x.nsc;
    par[i]=x.par_out;maint[i]=x.maint;fol[i]=0.;lai[i]=0.;
    frad[i]=NA_REAL;net[i]=0.;gross[i]=0.;folresp[i]=0.;transp[i]=0.;
    interception[i]=0.;n_events[i]=x.n_rain_events;
 }
 auto fill_active=[&](int i, pnet401_legacy9022::SpringMonth401 const& x,
                      float intercepted){
    mo[i]=i+1;counter[i]=(double)x.rng_counter;
    water[i]=x.soil_water;snow[i]=x.snow;pet[i]=x.pet;
    evap[i]=x.evaporation;runoff[i]=x.runoff;leak[i]=x.leakage;
    nsc[i]=x.nsc;par[i]=x.par_out;maint[i]=x.maintenance;
    fol[i]=x.foliage;lai[i]=x.lai;frad[i]=x.frad;
    net[i]=x.net_psn;gross[i]=x.gross_psn;folresp[i]=x.fol_resp;
    transp[i]=x.transpiration;interception[i]=intercepted;
    n_events[i]=precipitation_events;
 };
 fill_active(4,r.summer.spring.may,0.f);
 for(int i=5;i<9;++i)
    fill_active(i,r.summer.summer[(size_t)i-5],
                 r.summer.summer_interception[(size_t)i-5]);
 for(int i=9;i<12;++i)
    fill_active(i,r.autumn[(size_t)i-9],r.autumn_interception[(size_t)i-9]);
 
 for(int i=0;i<n;++i){
   const float biom=i==11?r.final_biomass:(float)woody_root_biomass;
   biomass_out[i]=biom;
   age_out[i]=i==11?r.final_age:age;
   root_out[i]=std::nearbyintf((float)frac_below_g*biom);
   wood_out[i]=std::nearbyintf((1.f-(float)frac_below_g)*biom);
   leaf_litter[i]=i==9?r.autumn_leaf_fall[0]:0.f;
   woody_senescence[i]=i==11?r.autumn_wood_turnover[2]:0.f;
   annual_allocation[i]=i==11?r.autumn_allocation[2]:0.f;
 }
 auto monthly=DataFrame::create(_["month"]=mo,_["rng_counter"]=counter,
    _["snowpack"]=snow,_["soil_water"]=water,_["PET"]=pet,
    _["evaporation"]=evap,_["leakage"]=leak,_["runoff"]=runoff,
    _["maintenance"]=maint,_["NSC"]=nsc,
    _["subcanopy_PAR"]=par,_["precip_events"]=n_events,
    _["foliage"]=fol,_["LAI"]=lai,_["fRad"]=frad,
    _["net_psn"]=net,_["gross_psn"]=gross,
    _["fol_resp"]=folresp,_["transpiration"]=transp,
    _["interception"]=interception);
 auto annual=DataFrame::create(
    _["month"]=mo,_["age"]=age_out,_["biomass"]=biomass_out,
    _["root"]=root_out,_["wood"]=wood_out,
    _["foliage_senescence"]=leaf_litter,
    _["woody_senescence"]=woody_senescence,
    _["annual_allocation"]=annual_allocation);
 List events=List::create(
   wrap(r.summer.summer[0].rain_events_by_visit),wrap(r.summer.summer[1].rain_events_by_visit),
   wrap(r.summer.summer[2].rain_events_by_visit),wrap(r.summer.summer[3].rain_events_by_visit));
 return List::create(_["monthly"]=monthly,_["annual"]=annual,
   _["nextdouble"]=wrap(r.all_uniforms),
   _["rain_events_summer"]=events,
   _["rain_events_autumn"]=List::create(
      wrap(r.autumn[0].rain_events_by_visit),
      wrap(r.autumn[1].rain_events_by_visit),
      wrap(r.autumn[2].rain_events_by_visit)),
   _["rain_events_may"]=wrap(r.summer.spring.may.rain_events_by_visit),
   _["shuffle_zero_based"]=wrap(r.summer.spring.winter.shuffle),
   _["initial_rng_cursor"]=initial_rng_cursor,
   _["final_rng_cursor"]=(double)r.final_rng_counter,
   _["final_nsc"]=(double)r.final_nsc,
   _["final_water"]=(double)r.final_water,
   _["final_foliage"]=(double)r.final_foliage,
   _["final_biomass"]=(double)r.final_biomass,
   _["final_age"]=r.final_age);
}

// ----- Lot 02AA: stateful TWO-YEAR cohort trajectory, 1651-1652 -----
// This diagnostic is not the full PnET SpinUp, nor a CSR or landis_sim hook.
#include "legacy9022/pnet401_spinup_02aa.h"
// [[Rcpp::export]]
List pnet401_spinup_two_years_cpp(
 IntegerVector year,IntegerVector month,IntegerVector doy,
 NumericVector tmin,NumericVector tmax,NumericVector prec,NumericVector par0,
 double seed,double initial_rng_cursor,
 double latitude,double initial_nsc,double woody_root_biomass,double q10,
 double psn_min,double psn_opt,double psn_max,double maintenance_rate,
 double sand,double clay,double organic_matter,double density_factor,
 double gravel,double rooting_depth_mm,double snow_sublim_fraction,
 double prec_interception,double precip_loss_fraction,
 double leakage_fraction,int precipitation_events,
 int imax,double co2,double frac_fol,double fr_active_wood,
 double cfrac_biomass,double slwmax,double slwdel,double halfsat,
 double co2_halfsat_effect,double extinction,double fol_n,
 double amax_a,double amax_b,double dvpd1,double dvpd2,double h3,double h4,
 double psn_age_red,double leaf_on_min_t,int age,int longevity,
 double foliage_turnover,double root_turnover,double wood_turnover,
 double dnsc,double frac_below_g) {
 const int n=24;
 if(year.size()!=n||month.size()!=n||doy.size()!=n||
   tmin.size()!=n||tmax.size()!=n||prec.size()!=n||par0.size()!=n)
   stop("02AA requires exactly 24 complete calendar and climate observations");
 if(!R_finite(seed)||seed<0||seed>4294967295.||std::floor(seed)!=seed||
    !R_finite(initial_rng_cursor)||initial_rng_cursor<0||
    initial_rng_cursor>100000000.||std::floor(initial_rng_cursor)!=initial_rng_cursor)
   stop("02AA invalid seed/RNG initial offset");
 if(age!=1||longevity!=400||imax!=5||precipitation_events!=11)
   stop("02AA scope: one first-year pinustro cohort, 5 layers and 11 rain events");
 const int midmonths[12]={15,46,74,105,135,166,196,227,258,288,319,349};
 std::vector<pnet401_legacy9022::WinterInput401> wx;wx.reserve(n);
 for(int i=0;i<n;++i){
   int yyyy=i<12?1651:1652;
   int mo=i%12+1;
   int dayofyear=midmonths[mo-1]+((yyyy%4==0 &&
                   (yyyy%100!=0 || yyyy%400==0) && mo>2)?1:0);
   if(year[i]==NA_INTEGER||month[i]==NA_INTEGER||doy[i]==NA_INTEGER||
      year[i]!=yyyy||month[i]!=mo||doy[i]!=dayofyear)
     stop("02AA requires chronological Jan1651-Dec1652 C# DateTime day-of-year");
   wx.push_back({mo,dayofyear,(float)tmin[i],(float)tmax[i],
      (float)prec[i],(float)par0[i]});
 }
 auto soil=pnet401_legacy9022::soil_properties_401((float)sand,(float)clay,
   (float)organic_matter,(float)density_factor,(float)gravel);
 pnet401_legacy9022::SpringInputs401 sp={(float)co2,(float)frac_fol,(float)fr_active_wood,
   (float)cfrac_biomass,(float)slwmax,(float)slwdel,(float)halfsat,
   (float)co2_halfsat_effect,(float)extinction,(float)fol_n,
   (float)amax_a,(float)amax_b,(float)dvpd1,(float)dvpd2,
   (float)h3,(float)h4,(float)psn_age_red,(float)leaf_on_min_t,age,longevity};
 auto r=pnet401_legacy9022::two_years_401(wx,(uint32_t)seed,(uint64_t)initial_rng_cursor,
   (float)latitude,(float)initial_nsc,(float)woody_root_biomass,
   (float)q10,(float)psn_min,(float)psn_opt,(float)psn_max,
   (float)maintenance_rate,soil,(float)rooting_depth_mm,
   (float)snow_sublim_fraction,(float)prec_interception,
   (float)precip_loss_fraction,(float)leakage_fraction,
   precipitation_events,imax,sp,(float)foliage_turnover,
   (float)root_turnover,(float)wood_turnover,(float)dnsc,(float)frac_below_g);
 IntegerVector years(12),months(12),ages(12),rain_events(12);
 NumericVector rng(12),water(12),snow(12),pet(12),evap(12),runoff(12),
   leak(12),nsc(12),par(12),maint(12),fol(12),lai(12),frad(12),
   net(12),gross(12),folresp(12),transp(12),intercept(12),
   biomass(12),roots(12),woods(12),woodturn(12),allocation(12),litter(12);
 List rain_counts(12);
 for(int i=0;i<12;++i){
   const auto& v=r.second[(size_t)i];
   years[i]=1652;months[i]=i+1;ages[i]=r.second_age[(size_t)i];
   rain_events[i]=precipitation_events;
   rng[i]=(double)v.rng_counter;water[i]=v.soil_water;snow[i]=v.snow;
   pet[i]=v.pet;evap[i]=v.evaporation;runoff[i]=v.runoff;
   leak[i]=v.leakage;nsc[i]=v.nsc;par[i]=v.par_out;
   maint[i]=v.maintenance;fol[i]=v.foliage;lai[i]=v.lai;
   frad[i]=v.frad;net[i]=v.net_psn;gross[i]=v.gross_psn;
   folresp[i]=v.fol_resp;transp[i]=v.transpiration;
   intercept[i]=r.second_interception[(size_t)i];
   biomass[i]=r.second_biomass[(size_t)i];
   roots[i]=std::nearbyintf((float)frac_below_g*(float)biomass[i]);
   woods[i]=std::nearbyintf((1.f-(float)frac_below_g)*(float)biomass[i]);
   woodturn[i]=r.second_wood_turnover[(size_t)i];
   allocation[i]=r.second_allocation[(size_t)i];
   litter[i]=r.second_leaf_fall[(size_t)i];
   rain_counts[i]=wrap(v.rain_events_by_visit);
 }
 List frame_columns;
 frame_columns["year"]=years;frame_columns["month"]=months;
 frame_columns["rng_counter"]=rng;
 frame_columns["snowpack"]=snow;frame_columns["soil_water"]=water;
 frame_columns["PET"]=pet;frame_columns["evaporation"]=evap;
 frame_columns["leakage"]=leak;frame_columns["runoff"]=runoff;
 frame_columns["maintenance"]=maint;frame_columns["NSC"]=nsc;
 frame_columns["subcanopy_PAR"]=par;
 frame_columns["precip_events"]=rain_events;
 frame_columns["foliage"]=fol;frame_columns["LAI"]=lai;
 frame_columns["fRad"]=frad;
 frame_columns["net_psn"]=net;frame_columns["gross_psn"]=gross;
 frame_columns["fol_resp"]=folresp;
 frame_columns["transpiration"]=transp;
 frame_columns["interception"]=intercept;
 frame_columns["age"]=ages;frame_columns["biomass"]=biomass;
 frame_columns["root"]=roots;frame_columns["wood"]=woods;
 frame_columns["wood_turnover"]=woodturn;
 frame_columns["annual_allocation"]=allocation;
 frame_columns["foliage_litter"]=litter;
 DataFrame out(frame_columns);
 return List::create(
   _["second_year"]=out,
   _["rain_events_second_year"]=rain_counts,
   _["nextdouble_second_year"]=wrap(r.second_uniforms),
   _["nextdouble_first_year"]=wrap(r.year1.all_uniforms),
   _["year1_final_rng_cursor"]=(double)r.year1.final_rng_counter,
   _["year1_final_nsc"]=(double)r.year1.final_nsc,
   _["year1_final_water"]=(double)r.year1.final_water,
   _["year1_final_snow"]=(double)r.year1.final_snow,
   _["year1_final_foliage"]=(double)r.year1.final_foliage,
   _["year1_final_biomass"]=(double)r.year1.final_biomass,
   _["year1_final_age"]=r.year1.final_age,
   _["final_rng_cursor"]=(double)r.final_rng_cursor,
   _["final_nsc"]=(double)r.final_nsc,
   _["final_water"]=(double)r.final_water,
   _["final_snow"]=(double)r.final_snow,
   _["final_foliage"]=(double)r.final_foliage,
   _["final_biomass"]=(double)r.final_biomass,
   _["final_age"]=r.final_age);
}


// ----- Lot 02AB: stateful TEN-YEAR cohort trajectory, 1651-1660 -----
// This diagnostic is not the full PnET SpinUp, nor a CSR or landis_sim hook.
#include "legacy9022/pnet401_spinup_02ab.h"
// [[Rcpp::export]]
List pnet401_spinup_ten_years_cpp(
 IntegerVector year,IntegerVector month,IntegerVector doy,
 NumericVector tmin,NumericVector tmax,NumericVector prec,NumericVector par0,
 double seed,double initial_rng_cursor,
 double latitude,double initial_nsc,double woody_root_biomass,double q10,
 double psn_min,double psn_opt,double psn_max,double maintenance_rate,
 double sand,double clay,double organic_matter,double density_factor,
 double gravel,double rooting_depth_mm,double snow_sublim_fraction,
 double prec_interception,double precip_loss_fraction,
 double leakage_fraction,int precipitation_events,
 int imax,double co2,double frac_fol,double fr_active_wood,
 double cfrac_biomass,double slwmax,double slwdel,double halfsat,
 double co2_halfsat_effect,double extinction,double fol_n,
 double amax_a,double amax_b,double dvpd1,double dvpd2,double h3,double h4,
 double psn_age_red,double leaf_on_min_t,int age,int longevity,
 double foliage_turnover,double root_turnover,double wood_turnover,
 double dnsc,double frac_below_g) {
 const int n=120;
 if(year.size()!=n||month.size()!=n||doy.size()!=n||
   tmin.size()!=n||tmax.size()!=n||prec.size()!=n||par0.size()!=n)
   stop("02AB requires exactly 120 complete calendar and climate observations");
 if(!R_finite(seed)||seed<0||seed>4294967295.||std::floor(seed)!=seed||
    !R_finite(initial_rng_cursor)||initial_rng_cursor<0||
    initial_rng_cursor>100000000.||std::floor(initial_rng_cursor)!=initial_rng_cursor)
   stop("02AB invalid seed/RNG initial offset");
 if(age!=1||longevity!=400||imax!=5||precipitation_events!=11)
   stop("02AB scope: one first-year pinustro cohort, 5 layers and 11 rain events");
 const int midmonths[12]={15,46,74,105,135,166,196,227,258,288,319,349};
 std::vector<pnet401_legacy9022::WinterInput401> wx;wx.reserve(n);
 for(int i=0;i<n;++i){
   int yyyy=1651+i/12;
   int mo=i%12+1;
   int dayofyear=midmonths[mo-1]+((yyyy%4==0 &&
                   (yyyy%100!=0 || yyyy%400==0) && mo>2)?1:0);
   if(year[i]==NA_INTEGER||month[i]==NA_INTEGER||doy[i]==NA_INTEGER||
      year[i]!=yyyy||month[i]!=mo||doy[i]!=dayofyear)
     stop("02AB requires chronological Jan1651-Dec1660 C# DateTime day-of-year");
   wx.push_back({mo,dayofyear,(float)tmin[i],(float)tmax[i],
      (float)prec[i],(float)par0[i]});
 }
 auto soil=pnet401_legacy9022::soil_properties_401((float)sand,(float)clay,
   (float)organic_matter,(float)density_factor,(float)gravel);
 pnet401_legacy9022::SpringInputs401 sp={(float)co2,(float)frac_fol,(float)fr_active_wood,
   (float)cfrac_biomass,(float)slwmax,(float)slwdel,(float)halfsat,
   (float)co2_halfsat_effect,(float)extinction,(float)fol_n,
   (float)amax_a,(float)amax_b,(float)dvpd1,(float)dvpd2,
   (float)h3,(float)h4,(float)psn_age_red,(float)leaf_on_min_t,age,longevity};
 auto r=pnet401_legacy9022::ten_years_401(wx,(uint32_t)seed,(uint64_t)initial_rng_cursor,
   (float)latitude,(float)initial_nsc,(float)woody_root_biomass,
   (float)q10,(float)psn_min,(float)psn_opt,(float)psn_max,
   (float)maintenance_rate,soil,(float)rooting_depth_mm,
   (float)snow_sublim_fraction,(float)prec_interception,
   (float)precip_loss_fraction,(float)leakage_fraction,
   precipitation_events,imax,sp,(float)foliage_turnover,
   (float)root_turnover,(float)wood_turnover,(float)dnsc,(float)frac_below_g);
 // Guard every native vector before wrapping into Rcpp output columns.
 // The previous 02AB prototype wrote 108 months into 12-element R vectors.
 const size_t n_cont=108;
 if(r.continued.size()!=n_cont || r.continued_age.size()!=n_cont ||
    r.continued_interception.size()!=n_cont ||
    r.continued_biomass.size()!=n_cont ||
    r.continued_wood_turnover.size()!=n_cont ||
    r.continued_allocation.size()!=n_cont ||
    r.continued_leaf_fall.size()!=n_cont)
   stop("02AB: inconsistent native output lengths (expected 108 months)");
 IntegerVector years(108),months(108),ages(108),rain_events(108);
 NumericVector rng(108),water(108),snow(108),pet(108),evap(108),runoff(108),
   leak(108),nsc(108),par(108),maint(108),fol(108),lai(108),frad(108),
   net(108),gross(108),folresp(108),transp(108),intercept(108),
   biomass(108),roots(108),woods(108),woodturn(108),allocation(108),litter(108);
 List rain_counts(108);
 for(int i=0;i<108;++i){
   const auto& v=r.continued[(size_t)i];
   years[i]=1652+i/12;months[i]=i%12+1;ages[i]=r.continued_age[(size_t)i];
   rain_events[i]=precipitation_events;
   rng[i]=(double)v.rng_counter;water[i]=v.soil_water;snow[i]=v.snow;
   pet[i]=v.pet;evap[i]=v.evaporation;runoff[i]=v.runoff;
   leak[i]=v.leakage;nsc[i]=v.nsc;par[i]=v.par_out;
   maint[i]=v.maintenance;fol[i]=v.foliage;lai[i]=v.lai;
   frad[i]=v.frad;net[i]=v.net_psn;gross[i]=v.gross_psn;
   folresp[i]=v.fol_resp;transp[i]=v.transpiration;
   intercept[i]=r.continued_interception[(size_t)i];
   biomass[i]=r.continued_biomass[(size_t)i];
   roots[i]=std::nearbyintf((float)frac_below_g*(float)biomass[i]);
   woods[i]=std::nearbyintf((1.f-(float)frac_below_g)*(float)biomass[i]);
   woodturn[i]=r.continued_wood_turnover[(size_t)i];
   allocation[i]=r.continued_allocation[(size_t)i];
   litter[i]=r.continued_leaf_fall[(size_t)i];
   rain_counts[i]=wrap(v.rain_events_by_visit);
 }
 List frame_columns;
 frame_columns["year"]=years;frame_columns["month"]=months;
 frame_columns["rng_counter"]=rng;
 frame_columns["snowpack"]=snow;frame_columns["soil_water"]=water;
 frame_columns["PET"]=pet;frame_columns["evaporation"]=evap;
 frame_columns["leakage"]=leak;frame_columns["runoff"]=runoff;
 frame_columns["maintenance"]=maint;frame_columns["NSC"]=nsc;
 frame_columns["subcanopy_PAR"]=par;
 frame_columns["precip_events"]=rain_events;
 frame_columns["foliage"]=fol;frame_columns["LAI"]=lai;
 frame_columns["fRad"]=frad;
 frame_columns["net_psn"]=net;frame_columns["gross_psn"]=gross;
 frame_columns["fol_resp"]=folresp;
 frame_columns["transpiration"]=transp;
 frame_columns["interception"]=intercept;
 frame_columns["age"]=ages;frame_columns["biomass"]=biomass;
 frame_columns["root"]=roots;frame_columns["wood"]=woods;
 frame_columns["wood_turnover"]=woodturn;
 frame_columns["annual_allocation"]=allocation;
 frame_columns["foliage_litter"]=litter;
 DataFrame out(frame_columns);
 return List::create(
   _["continued_years"]=out,
   _["rain_events_continued_years"]=rain_counts,
   _["nextdouble_continued_years"]=wrap(r.continued_uniforms),
   _["nextdouble_first_year"]=wrap(r.year1.all_uniforms),
   _["year1_final_rng_cursor"]=(double)r.year1.final_rng_counter,
   _["year1_final_nsc"]=(double)r.year1.final_nsc,
   _["year1_final_water"]=(double)r.year1.final_water,
   _["year1_final_snow"]=(double)r.year1.final_snow,
   _["year1_final_foliage"]=(double)r.year1.final_foliage,
   _["year1_final_biomass"]=(double)r.year1.final_biomass,
   _["year1_final_age"]=r.year1.final_age,
   _["final_rng_cursor"]=(double)r.final_rng_cursor,
   _["final_nsc"]=(double)r.final_nsc,
   _["final_water"]=(double)r.final_water,
   _["final_snow"]=(double)r.final_snow,
   _["final_foliage"]=(double)r.final_foliage,
   _["final_biomass"]=(double)r.final_biomass,
   _["final_age"]=r.final_age);
}

// ----- Lot 02AB.2: long isolated single-cohort historical trajectory -----
// It does not emulate later cohorts introduced during full community SpinUp.
// [[Rcpp::export]]
List pnet401_spinup_historical_isolated_cpp(
 IntegerVector year,IntegerVector month,IntegerVector doy,
 NumericVector tmin,NumericVector tmax,NumericVector prec,NumericVector par0,
 double seed,double initial_rng_cursor,
 double latitude,double initial_nsc,double woody_root_biomass,double q10,
 double psn_min,double psn_opt,double psn_max,double maintenance_rate,
 double sand,double clay,double organic_matter,double density_factor,
 double gravel,double rooting_depth_mm,double snow_sublim_fraction,
 double prec_interception,double precip_loss_fraction,
 double leakage_fraction,int precipitation_events,
 int imax,double co2,double frac_fol,double fr_active_wood,
 double cfrac_biomass,double slwmax,double slwdel,double halfsat,
 double co2_halfsat_effect,double extinction,double fol_n,
 double amax_a,double amax_b,double dvpd1,double dvpd2,double h3,double h4,
 double psn_age_red,double leaf_on_min_t,int age,int longevity,
 double foliage_turnover,double root_turnover,double wood_turnover,
 double dnsc,double frac_below_g) {
 const int n=year.size();
 if(n<120 || n>4200 || n%12!=0) stop("02AB2 requires whole years of climate (120..4200 months)");
 if(year.size()!=n||month.size()!=n||doy.size()!=n||
   tmin.size()!=n||tmax.size()!=n||prec.size()!=n||par0.size()!=n)
   stop("02AB2 requires identical vector lengths");
 if(!R_finite(seed)||seed<0||seed>4294967295.||std::floor(seed)!=seed||
    !R_finite(initial_rng_cursor)||initial_rng_cursor<0||
    initial_rng_cursor>100000000.||std::floor(initial_rng_cursor)!=initial_rng_cursor)
   stop("02AB invalid seed/RNG initial offset");
 if(age!=1||longevity!=400||imax!=5||precipitation_events!=11)
   stop("02AB scope: one first-year pinustro cohort, 5 layers and 11 rain events");
 const int midmonths[12]={15,46,74,105,135,166,196,227,258,288,319,349};
 std::vector<pnet401_legacy9022::WinterInput401> wx;wx.reserve(n);
 for(int i=0;i<n;++i){
   int yyyy=1651+i/12;
   int mo=i%12+1;
   int dayofyear=midmonths[mo-1]+((yyyy%4==0 &&
                   (yyyy%100!=0 || yyyy%400==0) && mo>2)?1:0);
   if(year[i]==NA_INTEGER||month[i]==NA_INTEGER||doy[i]==NA_INTEGER||
      year[i]!=yyyy||month[i]!=mo||doy[i]!=dayofyear)
     stop("02AB2 requires Jan1651-onward chronological years with C# leap-year calendar");
   wx.push_back({mo,dayofyear,(float)tmin[i],(float)tmax[i],
      (float)prec[i],(float)par0[i]});
 }
 auto soil=pnet401_legacy9022::soil_properties_401((float)sand,(float)clay,
   (float)organic_matter,(float)density_factor,(float)gravel);
 pnet401_legacy9022::SpringInputs401 sp={(float)co2,(float)frac_fol,(float)fr_active_wood,
   (float)cfrac_biomass,(float)slwmax,(float)slwdel,(float)halfsat,
   (float)co2_halfsat_effect,(float)extinction,(float)fol_n,
   (float)amax_a,(float)amax_b,(float)dvpd1,(float)dvpd2,
   (float)h3,(float)h4,(float)psn_age_red,(float)leaf_on_min_t,age,longevity};
 auto r=pnet401_legacy9022::historical_isolated_401(wx,(uint32_t)seed,(uint64_t)initial_rng_cursor,
   (float)latitude,(float)initial_nsc,(float)woody_root_biomass,
   (float)q10,(float)psn_min,(float)psn_opt,(float)psn_max,
   (float)maintenance_rate,soil,(float)rooting_depth_mm,
   (float)snow_sublim_fraction,(float)prec_interception,
   (float)precip_loss_fraction,(float)leakage_fraction,
   precipitation_events,imax,sp,(float)foliage_turnover,
   (float)root_turnover,(float)wood_turnover,(float)dnsc,(float)frac_below_g);
 // Guard every native vector before wrapping into Rcpp output columns.
 // The previous 02AB prototype wrote 108 months into 12-element R vectors.
 const size_t n_cont=(size_t)(n-12);
 if(r.continued.size()!=n_cont || r.continued_age.size()!=n_cont ||
    r.continued_interception.size()!=n_cont ||
    r.continued_biomass.size()!=n_cont ||
    r.continued_wood_turnover.size()!=n_cont ||
    r.continued_allocation.size()!=n_cont ||
    r.continued_leaf_fall.size()!=n_cont)
   stop("02AB: inconsistent native output lengths (expected n-12 months)");
 IntegerVector years(n_cont),months(n_cont),ages(n_cont),rain_events(n_cont);
 NumericVector rng(n_cont),water(n_cont),snow(n_cont),pet(n_cont),evap(n_cont),runoff(n_cont),
   leak(n_cont),nsc(n_cont),par(n_cont),maint(n_cont),fol(n_cont),lai(n_cont),frad(n_cont),
   net(n_cont),gross(n_cont),folresp(n_cont),transp(n_cont),intercept(n_cont),
   biomass(n_cont),roots(n_cont),woods(n_cont),woodturn(n_cont),allocation(n_cont),litter(n_cont);
 List rain_counts(n_cont);
 for(size_t i=0;i<n_cont;++i){
   const auto& v=r.continued[(size_t)i];
   years[i]=1652+(int)i/12;months[i]=(int)i%12+1;ages[i]=r.continued_age[(size_t)i];
   rain_events[i]=precipitation_events;
   rng[i]=(double)v.rng_counter;water[i]=v.soil_water;snow[i]=v.snow;
   pet[i]=v.pet;evap[i]=v.evaporation;runoff[i]=v.runoff;
   leak[i]=v.leakage;nsc[i]=v.nsc;par[i]=v.par_out;
   maint[i]=v.maintenance;fol[i]=v.foliage;lai[i]=v.lai;
   frad[i]=v.frad;net[i]=v.net_psn;gross[i]=v.gross_psn;
   folresp[i]=v.fol_resp;transp[i]=v.transpiration;
   intercept[i]=r.continued_interception[(size_t)i];
   biomass[i]=r.continued_biomass[(size_t)i];
   roots[i]=std::nearbyintf((float)frac_below_g*(float)biomass[i]);
   woods[i]=std::nearbyintf((1.f-(float)frac_below_g)*(float)biomass[i]);
   woodturn[i]=r.continued_wood_turnover[(size_t)i];
   allocation[i]=r.continued_allocation[(size_t)i];
   litter[i]=r.continued_leaf_fall[(size_t)i];
   rain_counts[i]=wrap(v.rain_events_by_visit);
 }
 List frame_columns;
 frame_columns["year"]=years;frame_columns["month"]=months;
 frame_columns["rng_counter"]=rng;
 frame_columns["snowpack"]=snow;frame_columns["soil_water"]=water;
 frame_columns["PET"]=pet;frame_columns["evaporation"]=evap;
 frame_columns["leakage"]=leak;frame_columns["runoff"]=runoff;
 frame_columns["maintenance"]=maint;frame_columns["NSC"]=nsc;
 frame_columns["subcanopy_PAR"]=par;
 frame_columns["precip_events"]=rain_events;
 frame_columns["foliage"]=fol;frame_columns["LAI"]=lai;
 frame_columns["fRad"]=frad;
 frame_columns["net_psn"]=net;frame_columns["gross_psn"]=gross;
 frame_columns["fol_resp"]=folresp;
 frame_columns["transpiration"]=transp;
 frame_columns["interception"]=intercept;
 frame_columns["age"]=ages;frame_columns["biomass"]=biomass;
 frame_columns["root"]=roots;frame_columns["wood"]=woods;
 frame_columns["wood_turnover"]=woodturn;
 frame_columns["annual_allocation"]=allocation;
 frame_columns["foliage_litter"]=litter;
 DataFrame out(frame_columns);
 return List::create(
   _["continued_years"]=out,
   _["scope"]="ISOLATED_SINGLE_COHORT_NOT_FULL_COMMUNITY_SPINUP",
   _["months_total"]=n,
   _["rain_events_continued_years"]=rain_counts,
   _["nextdouble_continued_years"]=wrap(r.continued_uniforms),
   _["nextdouble_first_year"]=wrap(r.year1.all_uniforms),
   _["year1_final_rng_cursor"]=(double)r.year1.final_rng_counter,
   _["year1_final_nsc"]=(double)r.year1.final_nsc,
   _["year1_final_water"]=(double)r.year1.final_water,
   _["year1_final_snow"]=(double)r.year1.final_snow,
   _["year1_final_foliage"]=(double)r.year1.final_foliage,
   _["year1_final_biomass"]=(double)r.year1.final_biomass,
   _["year1_final_age"]=r.year1.final_age,
   _["final_rng_cursor"]=(double)r.final_rng_cursor,
   _["final_nsc"]=(double)r.final_nsc,
   _["final_water"]=(double)r.final_water,
   _["final_snow"]=(double)r.final_snow,
   _["final_foliage"]=(double)r.final_foliage,
   _["final_biomass"]=(double)r.final_biomass,
   _["final_age"]=r.final_age);
}
