#pragma once
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <array>
#include <algorithm>
namespace pnet73 {
// Port of Landis.Library.Biomass.Pool and PnET SiteCohorts.AddLitter.
struct Pool {
 double mass=0, decay=0, initial=0;
 void add(double incoming,double k){double total=mass+incoming;decay=total==0?0:(mass*decay+incoming*k)/total;mass=total;}
 double decompose(){double old=mass;double v=mass*std::exp(-decay);if(!(v>=0&&v<4294967296.))throw std::runtime_error("pool mass outside uint range");mass=static_cast<std::uint32_t>(v);return old-mass;}
 double reduce(double fraction){if(!(fraction>=0&&fraction<=1))throw std::invalid_argument("pool reduction");double lost=mass*fraction;mass-=lost;return lost;}
};
struct Pools {Pool litter,woody;double respiration=0;};
struct Aet {std::array<float,12> month{};float sum()const{double s=0;for(float x:month)s+=x;return static_cast<float>(s);}void set(int m,float value){month.at(m-1)=value;}};
inline double litter_k(float aet,float lignin){return std::max(0.3,(-0.5365+(0.00241*aet))-(((-0.01586+(0.000056*aet))*lignin*100)));}
inline void add_litter(Pools& p,const Aet& a,float mass,float lignin){p.litter.add(mass,litter_k(a.sum(),lignin));}
inline void mortality(Pools& p,const Aet& a,float biomass,float foliage,float below,float kw,float lignin){p.woody.add(static_cast<float>(std::nearbyint(double((1.f-below)*biomass))),kw);p.woody.add(static_cast<float>(std::nearbyint(double(below*biomass))),kw);add_litter(p,a,foliage,lignin);}
}
