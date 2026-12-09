#pragma once
#include <limits>
#include <cmath>
#include <stdexcept>
#include <vector>
namespace pnet76 {
// SiteCohorts.Grow(): first minimum, strict ColdTol, only after spin-up.
struct Extreme {float temperature=std::numeric_limits<float>::max();int month=-1;};
inline Extreme extreme(const std::vector<float>& t,float winter_std,bool after_spinup){
 Extreme e;if(!after_spinup)return e;
 for(size_t i=0;i<t.size();++i){float x=t[i]-static_cast<float>(3.0*static_cast<double>(winter_std));if(x<e.temperature){e.temperature=x;e.month=static_cast<int>(i);}}return e;
}
inline bool cold(const Extreme& e,float tol,int month){return e.month>=0&&e.month==month&&e.temperature<tol;}
inline int marker(float t,float winter_std){return static_cast<int>(std::floor(static_cast<double>(t)-3.0*static_cast<double>(winter_std)));}
inline float validate_defol(float x){if(!std::isfinite(x)||x<0.f||x>1.f)throw std::invalid_argument("defoliation must be in [0,1]");return x;}
}
