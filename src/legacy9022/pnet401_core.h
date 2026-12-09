#ifndef LANDISR_LEGACY9022_PNET401_CORE_HPP
#define LANDISR_LEGACY9022_PNET401_CORE_HPP
// Literal numerical port of selected LANDIS-II PnET-Succession v4.0.1 functions.
// Source: tag v4.0.1, src/Cohort.cs / src/Hydrology.cs.
// This header deliberately has no Rcpp dependency so the SAME arithmetic
// can be compiled and unit-tested with standalone C++ on Linux.
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <vector>

namespace pnet401_legacy9022 {
inline float csharp_round(float x) {
  // System.Math.Round uses midpoint-to-even, not std::round (away-from-zero).
  return static_cast<float>(std::nearbyint(static_cast<double>(x)));
}
struct Birth {
  int age;
  float nsc;
  float total_biomass;
  float biomassmax;
  float foliage;
  float root;
  float wood;
  float factive;
  int cold_kill;
};
inline Birth born(float initial_nsc, float dnsc, float frac_below_g,
                  float fr_act_wd) {
  if (!std::isfinite(initial_nsc) || !std::isfinite(dnsc) ||
      !std::isfinite(frac_below_g) || !std::isfinite(fr_act_wd) ||
      initial_nsc < 0.f || initial_nsc > 65535.f || dnsc <= 0.f ||
      frac_below_g < 0.f || frac_below_g >= 1.f || fr_act_wd < 0.f)
    throw std::invalid_argument("Invalid PnET cohort birth parameters");
  // Cohort.cs: nsc=(ushort)species.InitialNSC;
  // biomass=(uint)(1F/species.DNSC * (ushort)species.InitialNSC).
  const float nsc = static_cast<float>(static_cast<uint16_t>(initial_nsc));
  const float biomass_float = (1.f / dnsc) * nsc;
  if (!std::isfinite(biomass_float) || biomass_float < 0.f ||
      biomass_float > static_cast<float>(std::numeric_limits<uint32_t>::max()))
    throw std::overflow_error("PnET initial biomass out of 32-bit range");
  const float biomass = static_cast<float>(static_cast<uint32_t>(biomass_float));
  const float root = csharp_round(frac_below_g * biomass);
  const float wood = csharp_round((1.f - frac_below_g) * biomass);
  const float factive = static_cast<float>(std::exp(static_cast<double>(-fr_act_wd * biomass)));
  return {1, nsc, biomass, biomass, 0.f, root, wood, factive,
          std::numeric_limits<int>::max()};
}
inline float fage(int age, int longevity, float age_red) {
  if (age < 1 || longevity <= 0 || !std::isfinite(age_red))
    throw std::invalid_argument("Invalid PnET age response inputs");
  const float exponent = static_cast<float>(std::pow(static_cast<double>(static_cast<float>(age) / static_cast<float>(longevity)),
                                                      static_cast<double>(age_red)));
  return std::max(0.f, 1.f - exponent);
}
inline float frad(float radiation, float half_sat) {
  if (!std::isfinite(radiation) || !std::isfinite(half_sat) ||
      radiation < 0.f || half_sat <= 0.f)
    throw std::invalid_argument("Invalid PnET radiation response inputs");
  return radiation / (radiation + half_sat);
}
inline float fwater(float H1, float H2, float H3, float H4, float phead) {
  if (!std::isfinite(H1) || !std::isfinite(H2) || !std::isfinite(H3) ||
      !std::isfinite(H4) || !std::isfinite(phead))
    throw std::invalid_argument("Non-finite PnET water stress inputs");
  float minThreshold = H1;
  if (H2 <= H1) minThreshold = H2;
  if (phead <= H1) return 0.f;
  else if (phead < minThreshold || phead >= H4) return 0.f;
  else if (phead > H3) return 1.f - ((phead - H3) / (H4 - H3));
  else if (phead < H2) return (1.0f/(H2-H1))*phead - (H1/(H2-H1));
  else return 1.f;
}
inline float nsc_fraction(float nsc, float foliage, float biomass, float factive) {
  return nsc / (factive * (biomass + foliage));
}
inline float add_water(float water, float add_mm, float active_soil_depth) {
  if (!std::isfinite(water) || !std::isfinite(add_mm) ||
      !std::isfinite(active_soil_depth) || water < 0.f || active_soil_depth < 0.f)
    throw std::invalid_argument("Invalid PnET soil water arguments");
  float adjWater = 0.f;
  if (active_soil_depth > 0.f) adjWater = add_mm / active_soil_depth;
  water += adjWater;
  if (water < 0.f) water = 0.f;
  return water;
}
inline std::vector<float> lai_layers(float foliage, float slwmax, float slwdel, int imax) {
  if (imax <= 0 || imax > 10000 || !std::isfinite(foliage) ||
      !std::isfinite(slwmax) || !std::isfinite(slwdel) || foliage < 0.f)
    throw std::invalid_argument("Invalid PnET LAI inputs");
  std::vector<float> lai(static_cast<size_t>(imax), 0.f);
  for (int index = 0; index < imax; ++index) {
    float sum = 0.f;
    for (int i = 0; i < index; ++i) sum += lai[static_cast<size_t>(i)];
    const float lai_max = static_cast<float>(std::max(0.01, static_cast<double>(25.f - sum)));
    const float denominator = slwmax - slwdel * index * (1.f / static_cast<float>(imax)) * foliage;
    float value = (1.f / static_cast<float>(imax)) * foliage / denominator;
    if (foliage > 0.f && value <= 0.f)
      value = lai_max / static_cast<float>(imax - index);
    else
      value = std::min(lai_max, value);
    lai[static_cast<size_t>(index)] = value;
  }
  return lai;
}
} // namespace pnet401_legacy9022
#endif
