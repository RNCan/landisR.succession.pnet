#ifndef LANDISR_LEGACY9022_PNET401_ACTIVE_HPP
#define LANDISR_LEGACY9022_PNET401_ACTIVE_HPP
// PnET-Succession v4.0.1, source-derived first foliage onset and C bookkeeping.
// Source: Extension-PnET-Succession tag v4.0.1 src/Cohort.cs
// CalculatePhotosynthesis() lines 523, 588-609, 665-677, 857-895.
// This is a SUBKERNEL, not a full monthly succession simulation.
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include "pnet401_core.h"

namespace pnet401_legacy9022 {
struct FirstFoliage {
  float initial_nsc, maintenance_first_layer, ideal_foliage, foliage,
        carbon_to_foliage, nsc_after_foliage, lai_total;
  bool leaf_on;
};
// Only valid when the cohort starts the month without foliage, is not cold-killed,
// has not been defoliated, and undergoes its first annual foliage flush
// (firstYear=true). For leaf-off months, only the first maintenance sublayer
// is calculated; the other sublayers belong to the monthly integration driver.
inline FirstFoliage first_foliage_onset(float nsc_before, float biomass,
     float active_fraction, float frac_fol, float cfrac_biomass,
     float maint_coefficient, float tmin, float leaf_on_min_t,
     float slwmax, float slwdel, int month, int imax) {
  const float input[] = {nsc_before,biomass,active_fraction,frac_fol,
        cfrac_biomass,maint_coefficient,tmin,leaf_on_min_t,slwmax,slwdel};
  for(float x: input) if(!std::isfinite(x))
    throw std::invalid_argument("Nonfinite first foliage input");
  if(nsc_before<0.f || biomass<0.f || active_fraction<0.f || active_fraction>1.f ||
     frac_fol<0.f || cfrac_biomass<=0.f || cfrac_biomass>1.f ||
     maint_coefficient<0.f || slwmax<=0.f || imax<1 || imax>10000 ||
     month<1 || month>5)
    throw std::invalid_argument("Invalid first foliage onset inputs");
  // Maintenance is consumed first, once for each sublayer; this is sublayer 1.
  float maintenance=(1.f/static_cast<float>(imax))*
      std::min(nsc_before, maint_coefficient*biomass);
  float nsc=nsc_before-maintenance;
  // C# historical decision, leaf_on initially FALSE.
  bool leaf_on=(tmin>leaf_on_min_t);
  float ideal=leaf_on ? frac_fol*active_fraction*biomass : 0.f;
  float foliage=0.f, allocated=0.f;
  if(leaf_on && ideal>foliage) {
    allocated=std::max(0.f, std::min(nsc, cfrac_biomass*(ideal-foliage)));
    foliage+=allocated/cfrac_biomass;
    nsc-=allocated;
  }
  float lai=0.f;
  for(float z : lai_layers(foliage,slwmax,slwdel,imax)) lai+=z;
  return {nsc_before,maintenance,ideal,foliage,allocated,nsc,lai,leaf_on};
}
struct CarbonClosure {float nsc_end, delta_carbon, carbon_to_foliage;};
// Diagnostics-driven monthly C conservation. Assumes the foliage production
// is the only C allocation in the month and the input fluxes are month totals.
// Net Psn and maintenance here are EXTERNAL inputs, not predictions.
inline CarbonClosure close_first_active_month(float nsc_april,
      float fol_april, float fol_may, float cfrac_biomass,
      float maintenance_total, float net_psn_total) {
  const float x[]={nsc_april,fol_april,fol_may,cfrac_biomass,
                   maintenance_total,net_psn_total};
  for(float v:x) if(!std::isfinite(v))
    throw std::invalid_argument("Nonfinite monthly carbon closure input");
  if(nsc_april<0.f || fol_april<0.f || fol_may<fol_april ||
     cfrac_biomass<=0.f || cfrac_biomass>1.f || maintenance_total<0.f)
    throw std::invalid_argument("Invalid monthly carbon closure inputs");
  float allocated=cfrac_biomass*(fol_may-fol_april);
  float delta=net_psn_total-maintenance_total-allocated;
  return {nsc_april+delta,delta,allocated};
}
}
#endif
