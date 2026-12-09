#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
// Port of Cohort.cs constructor (species, year_of_birth, SiteName), Accumulate,
// and SiteCohorts.cs AddNewCohort. No spatial seeding or dead-pool callbacks yet.
namespace pnet65 {
struct Recruit { std::string species; std::uint16_t age=1; float biomass=0, biomassmax=0, fol=0, nsc=0; bool firstYear=true; };
inline Recruit newborn(const std::string& species,float initialNSC,float dnsc) {
 if(!std::isfinite(initialNSC)||initialNSC<0||initialNSC>65535||!std::isfinite(dnsc)||dnsc<=0)throw std::invalid_argument("newborn parameters");
 Recruit c; c.species=species; c.nsc=static_cast<std::uint16_t>(initialNSC);
 float b=(1.0f/dnsc)*c.nsc;
 if(!std::isfinite(b)||b<0||double(b)>=4294967296.0)throw std::invalid_argument("newborn biomass overflow");
 c.biomass=static_cast<float>(static_cast<std::uint32_t>(b));c.biomassmax=c.biomass;return c;
}
inline void accumulate(Recruit& c,const Recruit& x) { c.biomass+=x.biomass; c.biomassmax=std::max(c.biomassmax,c.biomass); c.fol+=x.fol; }
// Preserve original behavior: if multiple young cohorts exist, copy biomass/fol
// of all except first into new cohort, then accumulate in first; no removal here.
inline bool add(std::vector<Recruit>& cohorts,Recruit newborn,int binSize) {
 if(binSize<=0)throw std::invalid_argument("cohort bin size");
 std::vector<std::size_t> young;for(std::size_t i=0;i<cohorts.size();++i)if(cohorts[i].species==newborn.species&&cohorts[i].age<binSize)young.push_back(i);
 if(young.empty()){cohorts.push_back(newborn);return true;}
 for(std::size_t k=1;k<young.size();++k)accumulate(newborn,cohorts[young[k]]);
 accumulate(cohorts[young[0]],newborn);return false;
}
// C# consumes a pair even when pest is zero (unless PreventEstablishment).
// Caller supplies shared Stream with next_double() convention already qualified.
template<class Stream> bool establish(float pest,bool prevent,Stream& rng) {
 if(prevent)return false;
 (void)rng.next_double();return pest>static_cast<float>(rng.next_double());
}
}
