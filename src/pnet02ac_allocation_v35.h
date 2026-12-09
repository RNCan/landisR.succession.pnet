#ifndef PNET02AC_FOLIAGE_V31_H
#define PNET02AC_FOLIAGE_V31_H
// LANDIS-II PnET-Succession 4.0.1, Cohort.CalculatePhotosynthesis(),
// block AFTER the phenology stage through BEFORE the final CalculateLAI().
// The caller supplies the float32 state at BEFORE_ALLOC. This routine does NOT
// predict maintenance respiration, phenology, recruitment, or canopy ordering.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <stdexcept>
namespace pnet02ac_v31 {
inline std::uint32_t bits(float x) { std::uint32_t y; std::memcpy(&y,&x,4); return y; }
inline float from_bits(std::uint32_t y) { float x; std::memcpy(&x,&y,4); return x; }
struct Input {
  int month;
  bool leaf_on, first_alloc, first_defol, first_year;
  float foliage, nsc, biomass, factivebiom, adjfracfol, fracfol,
        cfracbiomass, tofol, defolprop;
};
struct Output {
  float foliage, nsc, adjfracfol, idealfol, folalloc, folalloc2;
  bool first_alloc, first_defol;
  int branch; // 0 idle/leaf-off, 1 spring, 2 June, 3 strong refoliation,
              // 4 post-defoliation cost, 5 normal refoliation
};
inline Output predict(const Input& in) {
  if(in.month < 1 || in.month > 12) throw std::runtime_error("Mois invalide");
  Output out={in.foliage,in.nsc,in.adjfracfol,0.f,0.f,0.f,
              in.first_alloc,in.first_defol,0};
  if(in.leaf_on && in.first_year) out.adjfracfol=in.fracfol;
  // The value is calculated for telemetry even when leaf_on is FALSE; C#
  // does not evaluate IdealFol in that case, but the telemetry helper does.
  out.idealfol=(out.adjfracfol * in.factivebiom) * in.biomass;
  if(!in.leaf_on) return out;
  if(in.month<6) {
    if(out.idealfol > out.foliage) {
      out.folalloc=std::max(0.0f,std::min(out.nsc,
                     in.cfracbiomass * (out.idealfol-out.foliage)));
      out.foliage += out.folalloc/in.cfracbiomass;
      out.nsc -= out.folalloc;
      out.branch=1;
    }
  } else if(in.month==6) {
    if(out.first_defol) {
      // C# ReduceFoliage(double fraction): float is widened to double, then
      // 1.0-fraction is converted to float BEFORE multiplying by fol.
      const float factor=static_cast<float>(1.0-static_cast<double>(in.defolprop));
      out.foliage *= factor;
      out.first_defol=false;
      out.branch=2;
    }
  } else {
    if(in.defolprop > 0.0f && out.first_alloc) {
      if(static_cast<double>(in.defolprop)>0.60 && in.tofol==1.0f) {
        out.folalloc=std::max(0.0f,std::min(out.nsc,
                     in.cfracbiomass * ((0.70f*out.idealfol)-out.foliage)));
        out.folalloc2=std::max(0.0f,std::min(out.nsc,
                     in.cfracbiomass * ((0.95f*out.idealfol)-out.foliage)));
        out.foliage += out.folalloc/in.cfracbiomass;
        out.nsc -= out.folalloc2;
        out.branch=3;
      } else {
        out.folalloc=std::max(0.0f,std::min(out.nsc,
                     in.cfracbiomass * (0.10f*out.idealfol)));
        out.nsc -= out.folalloc;
        out.branch=4;
      }
      out.first_alloc=false;
    } else if(out.idealfol>out.foliage && out.first_alloc) {
      out.folalloc=std::max(0.0f,std::min(out.nsc,
                     in.cfracbiomass * (out.idealfol-out.foliage)));
      out.foliage += out.folalloc/in.cfracbiomass;
      out.nsc -= out.folalloc;
      out.first_alloc=false;
      out.branch=5;
    }
  }
  return out;
}
}
#endif
