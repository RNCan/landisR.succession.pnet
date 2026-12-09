#ifndef PNET02AC_PHENOLOGIE_V32_H
#define PNET02AC_PHENOLOGIE_V32_H
// PnET-Succession 4.0.1 (Cohort.cs, tag v4.0.1), exact C# branch
// AFTER_MAINT -> BEFORE_ALLOC, for JANUARY THROUGH NOVEMBER, AND non-annual DECEMBER VISITS.
// Reference commit 22a4b20e8a145c64f7c4644e628277abd2b45fcd.
// December index==4 is permitted ONLY when caller has just applied the annual turnover branch.
#include <cstdint>
#include <cstring>
#include <cmath>
#include <stdexcept>
namespace pnet02ac_v32 {
inline std::uint32_t bits(float x) {
    std::uint32_t v;
    std::memcpy(&v, &x, sizeof(v));
    return v;
}
inline float from_bits(std::uint32_t b) {
    float x;
    std::memcpy(&x, &b, sizeof(x));
    return x;
}
struct Input {
    int month, index;
    bool leaf_on, cold_kill, first_alloc, first_defol, first_year;
    float foliage, nsc, biomass, factivebiom, tofol, tmin, leafonmint,
          last_foliage_senescence;
};
struct Output {
    bool leaf_on, first_alloc, first_defol, first_year;
    float foliage, nsc, biomass, last_foliage_senescence, litter;
    int branch; // 0 unchanged / dormant, 1 leaf-on, 2 leaf-off+senescence, 3 cold kill
};
inline float senesce(Output& out, const Input& in) {
    // C# FoliageSenescence(), including NSCfrac computed as float32:
    // NSCfrac = nsc / (FActiveBiom * (biomass + fol));
    float litter = in.tofol * out.foliage;
    float nscfrac = out.nsc / (in.factivebiom * (out.biomass + out.foliage));
    if (nscfrac <= 0.01f) litter = out.foliage;
    out.foliage -= litter;
    out.last_foliage_senescence = litter;
    return litter;
}
inline Output predict(const Input& in) {
    if(in.month < 1 || in.month > 12 || in.index < 0 || in.index > 4)
        throw std::runtime_error("v35: indice mois invalide");
    Output out={in.leaf_on, in.first_alloc, in.first_defol, in.first_year,
                in.foliage, in.nsc, in.biomass, in.last_foliage_senescence,
                0.0f, 0};
    if(in.cold_kill) {
        out.leaf_on = false;
        out.nsc = 0.0f;
        out.litter = senesce(out,in);
        out.branch = 3;
    } else if(in.tmin <= in.leafonmint) {
        if(out.leaf_on) {
            out.leaf_on = false;
            out.litter = senesce(out,in);
            out.branch = 2;
        }
    } else {
        out.leaf_on = true;
        out.branch = 1;
    }
    return out;
}
} // namespace
#endif
