#ifndef LANDISR_PNET02AC_PSN_V42_H
#define LANDISR_PNET02AC_PSN_V42_H
// PnET-Succession 4.0.1, exact scalar operations qualified in v41.
// Inputs: environmental drivers provided by C# (NOT autonomous hydrology).
// Foliage comes from the persistent Rcpp cohort after allocation.
#include <cmath>
#include <stdexcept>
namespace pnet02ac_v42 {
struct Flux {float nonozone, folresp, gross, net, transp, transpre; bool capped;};
inline Flux predict(bool active,float fol,float fw,float frad,float fage,
  float ftempnet,float fozone,float ftempresp,float jco2,float jh2o,
  float capacity,int imax){
  if(!active)return {0.f,0.f,0.f,0.f,0.f,0.f,false};
  // C# IEEE-754 division: JH2O==0 with positive JCO2 gives +Inf WUE
  // and zero transpiration. Validated on the 1922 drought trajectory.
  if(imax<=0||!std::isfinite(jh2o)||(jh2o==0.f&&!(jco2>0.f)))
    throw std::invalid_argument("v42: invalid IMAX/JH2O");
  float nonozone=(1.f/(float)imax)*fw*frad*fage*ftempnet*fol;
  float net=nonozone*fozone;
  float folresp=fw*ftempresp*fol/(float)imax;
  float gross=net+folresp;
  float transpre=(float)(0.01227*(gross/(jco2/jh2o)));
  float transp=transpre;
  bool capped=transp>capacity;
  if(capped){
    transp=capacity;
    gross=(transp/0.01227f)*(jco2/jh2o);
    net=gross-folresp;
  }
  return {nonozone,folresp,gross,net,transp,transpre,capped};
}
}
#endif
