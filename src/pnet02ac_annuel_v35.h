#ifndef PNET02AC_ANNUEL_V35_H
#define PNET02AC_ANNUEL_V35_H
// LANDIS-R PnET 4.0.1, exact December index=IMAX-1 branch in Cohort.cs.
// Fixed reference commit 22a4b20e8a145c64f7c4644e628277abd2b45fcd.
// The C# methods Root and Wood use Math.Round (ties-to-even); senescence
// can be tested with recorded integer inputs and independently calculated ones.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <stdexcept>
namespace pnet02ac_v35 {
inline std::uint32_t bits(float f) {std::uint32_t u;std::memcpy(&u,&f,4);return u;}
inline float from_bits(std::uint32_t u) {float f;std::memcpy(&f,&u,4);return f;}
struct Input {
  float biomass, biomassmax, foliage, nsc, woody_senescence,
        foliage_senescence, fracbelowg, toroot, towood, dnsc, fractwd,
        tofol, active_before;
  int age, root_recorded, wood_recorded, total_recorded,
      init_biomass, current_time;
  bool leaf_on, first_alloc, first_defol, first_year, alive_recorded;
};
struct Output {
  float biomass, biomassmax, foliage, nsc, woody_senescence,
        foliage_senescence, senescence, allocation, litter,
        active_before_calculated, active_after;
  int age, root_calculated, wood_calculated, total_calculated;
  bool leaf_on, first_alloc, first_defol, first_year,
       alive_before_calculated, initial_biomass_test, death;
};
inline float factive(float fractwd, float biomass) {
  // C#: (float)Math.Exp(-species.FrActWd * biomass)
  return static_cast<float>(std::exp(static_cast<double>(-(fractwd*biomass))));
}
inline int bankers_round(float x) {
  if (!std::isfinite(x) || x < 0 || x > 2.0e9f)
    throw std::runtime_error("Biomasse invalide pour Math.Round");
  // C#: (uint)Math.Round(float) => float is promoted to double and rounded
  // to the nearest integer, with ties to even (Math.Round default).
  return static_cast<int>(std::nearbyint(static_cast<double>(x)));
}
inline Output predict(const Input& in, bool use_recorded_rootwood) {
  if(in.age < 1 || in.age > 65534 || in.init_biomass < 0 ||
     in.current_time < 0 || in.root_recorded < 0 || in.wood_recorded < 0)
    throw std::runtime_error("Entrees annuelles incompatibles");
  Output o{};
  o.biomass=in.biomass; o.biomassmax=in.biomassmax;
  o.foliage=in.foliage; o.nsc=in.nsc;
  o.woody_senescence=in.woody_senescence;
  o.foliage_senescence=in.foliage_senescence;
  o.age=in.age; o.leaf_on=in.leaf_on;
  o.first_alloc=in.first_alloc;o.first_defol=in.first_defol;
  o.first_year=in.first_year;
  o.active_before_calculated=factive(in.fractwd,in.biomass);
  // These three expressions match Cohort.Root, Cohort.Wood and TotalBiomass.
  const float above_fraction=1.0f-in.fracbelowg;
  o.root_calculated=bankers_round(in.fracbelowg*in.biomass);
  o.wood_calculated=bankers_round(above_fraction*in.biomass);
  o.total_calculated=bankers_round(in.biomass);
  // In C# the NSCfrac denominator is FActiveBiom*(biomass+fol), all float.
  const float denom=o.active_before_calculated*(o.biomass+o.foliage);
  o.alive_before_calculated=(o.nsc/denom)>0.01f;
  o.initial_biomass_test=in.current_time>0 && o.total_calculated<in.init_biomass;
  if(!o.alive_before_calculated) {
    o.nsc=0.0f;
    o.death=true;
  } else if(o.initial_biomass_test) {
    o.nsc=0.0f;
    o.leaf_on=false;
    // C# FoliageSenescence after nsc set to zero: all foliage to litter.
    o.litter=in.tofol*o.foliage;
    const float frac=o.nsc/(o.active_before_calculated*(o.biomass+o.foliage));
    if(frac<=0.01f) o.litter=o.foliage;
    o.foliage-=o.litter;
    o.foliage_senescence=o.litter;
    o.death=true;
  }
  const int root=use_recorded_rootwood?in.root_recorded:o.root_calculated;
  const int wood=use_recorded_rootwood?in.wood_recorded:o.wood_calculated;
  // C# implicit conversion of uint Root/Wood to float, then float math.
  o.senescence=static_cast<float>(root)*in.toroot + static_cast<float>(wood)*in.towood;
  o.biomass-=o.senescence;
  o.woody_senescence=o.senescence;
  const float active_now=factive(in.fractwd,o.biomass);
  o.allocation=std::max(o.nsc-(in.dnsc*active_now*o.biomass),0.0f);
  o.biomass+=o.allocation;
  o.biomassmax=std::max(o.biomassmax,o.biomass);
  o.nsc-=o.allocation;
  ++o.age;
  o.first_defol=true;
  o.first_alloc=true;
  o.active_after=factive(in.fractwd,o.biomass);
  return o;
}
}
#endif
