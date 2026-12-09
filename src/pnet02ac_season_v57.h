#pragma once
#include <array>
#include <cstdint>
#include "pnet02ac_canopy_v56.h"
namespace pnet57 {
// Mirrors StoreFRad and CalcAdjFracFol, separate from visit-level allocation.
struct Season {
  float adj=0.f,last=0.f,lo=0.f,hi=0.f,shape=0.f;
  std::vector<float> history;
  std::array<float,5> frad{};
  uint8_t seen=0; bool initialized=false;
  void init(int n,float a,float l,float low,float high,float sh,const std::vector<float>& h) {
    if(n!=5) throw std::runtime_error("invalid IMAX");
    adj=a;last=l;lo=low;hi=high;shape=sh;history=h;frad.fill(0.f);seen=0;initialized=true;
  }
  void visit(int ix,float f,float adjusted) {
    if(!initialized||ix<0||ix>=5||(seen&(1u<<ix))) throw std::runtime_error("duplicate seasonal sublayer");
    frad[ix]=f;seen|=uint8_t(1u<<ix);adj=adjusted;
  }
  void month(bool leaf) {
    if(initialized&&seen!=31)throw std::runtime_error("missing seasonal sublayer");
    if(leaf){if(!initialized)throw std::runtime_error("empty average");double sum=0;for(float v:frad)sum+=v;last=static_cast<float>(sum/frad.size());history.push_back(last);}
    seen=0;
  }
  void december(bool& firstyear) {if(!history.empty())firstyear=false;adj=pnet56::allocation(lo,hi,shape,history);history.clear();}
};
}
