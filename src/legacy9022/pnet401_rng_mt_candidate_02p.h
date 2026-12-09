#ifndef LANDISR_LEGACY9022_PNET401_RNG_MT_CANDIDATE_02P_HPP
#define LANDISR_LEGACY9022_PNET401_RNG_MT_CANDIDATE_02P_HPP
// Candidate MT19937 primitive for LANDIS-II Core v7, NOT verified against
// Troschuetz.Random 4.3.0's NextDouble and model initialization/consumption.
// A faithful LANDIS-II RNG must also match seeding, distribution sampling,
// and all random calls by the Core and active extensions before each event.
#include <random>
#include <sstream>
#include <string>
#include <stdexcept>
#include <cstdint>
#include <cmath>
#include <vector>
namespace pnet401_legacy9022 {
struct MTProbe401 {
 std::vector<double> uint32_values, uniforms;
 std::string end_state;
};
inline MTProbe401 mt_probe401(double seed, int n,
                        const std::string& from_state = std::string()) {
 if(n<0||n>200000)throw std::invalid_argument("02P requested draw count out of range");
 std::mt19937 mt;
 if(from_state.empty()) {
   if(!std::isfinite(seed)||seed<0||seed>4294967295.0||std::floor(seed)!=seed)
     throw std::invalid_argument("02P MT seed must be a uint32 integer");
   mt.seed(static_cast<uint32_t>(seed));
 } else {
   std::istringstream in(from_state);
   in >> mt;
   if(!in) throw std::invalid_argument("02P invalid MT state");
   // Reject trailing tokens: avoids silently accepting malformed checkpoints.
   std::string trailing;
   if(in >> trailing) throw std::invalid_argument("02P invalid MT state trailing data");
 }
 MTProbe401 out;
 out.uint32_values.reserve(n);out.uniforms.reserve(n);
 for(int k=0;k<n;++k){
   const uint32_t raw=mt();
   out.uint32_values.push_back(static_cast<double>(raw));
   // HYPOTHESIS ONLY: NextDouble = next_uint32 / 2^32.
   // Actual Troschuetz.Random 4.3.0 implementation MUST be checked.
   out.uniforms.push_back(static_cast<double>(raw)/4294967296.0);
 }
 std::ostringstream state;state<<mt;out.end_state=state.str();
 return out;
}
} // namespace pnet401_legacy9022
#endif
