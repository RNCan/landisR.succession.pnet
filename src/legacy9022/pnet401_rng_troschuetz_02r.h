#ifndef LANDISR_LEGACY9022_PNET401_RNG_TROSCHUETZ_02R_HPP
#define LANDISR_LEGACY9022_PNET401_RNG_TROSCHUETZ_02R_HPP
// Lot 02R: candidate exact MT19937Generator.NextDouble() conversion.
// The 02Q direct .NET experiment identified exact NextUInt matches, and
// mismatching NextDouble values separated by 1 / 2^32. For seeds 5489 and
// 546798046 the 02Q match counts (54,44) equal the parity-even counts.
// Hypothesis to CHECK against the genuine .NET CSV in 02R RGui:
//   NextDouble = (NextUInt() >> 1) * (1 / 2^31)
// Do NOT equate a fresh generator with global LANDIS-II Core RNG alignment.
#include "pnet401_rng_mt_candidate_02p.h"
#include <cmath>
#include <cstdint>
#include <vector>
#include <string>
namespace pnet401_legacy9022 {
struct MTTroschuetzProbe401 {
  std::vector<double> uint32_values;
  std::vector<double> nextdouble;
  std::vector<int> removed_low_bit;
  std::string end_state;
};
inline double convert_troschuetz_nextdouble_401(uint32_t word) {
  return static_cast<double>(word >> 1) / 2147483648.0;
}
inline MTTroschuetzProbe401 mt_troschuetz_probe401(double seed, int n,
                               const std::string& from_state=std::string()) {
  // A single next_uint32 word consumed per NextDouble, matching 02Q.
  auto previous=mt_probe401(seed,n,from_state);
  MTTroschuetzProbe401 v;
  v.uint32_values=std::move(previous.uint32_values);
  v.end_state=std::move(previous.end_state);
  v.nextdouble.reserve(v.uint32_values.size());
  v.removed_low_bit.reserve(v.uint32_values.size());
  for (double d : v.uint32_values) {
    const uint32_t word=static_cast<uint32_t>(d); // all 32 bits exact in double
    v.nextdouble.push_back(convert_troschuetz_nextdouble_401(word));
    v.removed_low_bit.push_back(static_cast<int>(word & 1U));
  }
  return v;
}
} // namespace pnet401_legacy9022
#endif
