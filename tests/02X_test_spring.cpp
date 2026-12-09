#include <cassert>
#include <cmath>
#include <cstdio>
#include "../src/legacy9022/pnet401_spinup_02x.h"
int main(){
 using namespace pnet401_legacy9022;
 auto soil=soil_properties_401(.13f,.55f,2.88f,1.f,0.f);
 std::vector<WinterInput401> wx={{1,15,-13.84f,-2.53f,35.46f,350.f},
  {2,46,-13.43f,-.87f,25.87f,520.f},{3,74,-7.35f,5.08f,43.34f,685.f},
  {4,105,-.28f,13.7f,75.55f,889.f},{5,135,4.91f,20.21f,110.41f,996.f}};
 SpringInputs401 s={375.f,.075f,.00004f,.45f,185.f,0.f,205.f,-.15f,.5f,
  1.6f,5.3f,21.5f,.05f,2.f,111.f,147.f,5.f,3.f,1,400};
 auto x=first_spring_401(wx,546798046u,455710,42,7,140,2,3,21,39,.005f,
  soil,1000,.15f,0,0,1.f,11,5,s);
 auto& r=x.may;
 auto close=[](double a,double b,double tol){return std::fabs(a-b)<=tol;};
 assert(x.winter.months.size()==4);
 assert(close(x.winter.final_state.water,.3984786,1e-6));
 assert(close(r.foliage,10.44136,2e-5));
 assert(close(r.lai,.05643981,1e-7));
 assert(close(r.frad,.8303191,2e-7));
 assert(close(r.par_out,968.2858,1e-3));
 assert(close(r.net_psn,5.457684,2e-5));
 assert(close(r.gross_psn,6.081144,2e-5));
 assert(close(r.fol_resp,.6234605,2e-6));
 assert(close(r.transpiration,1.373734,2e-5));
 assert(close(r.maintenance,.3963372,2e-5));
 assert(close(r.leakage,71.89619,5e-4));
 assert(close(r.evaporation,44.15396,5e-4));
 assert(close(r.pet,45.52769,5e-4));
 assert(close(r.soil_water,.3914647,2e-6));
 assert(close(r.nsc,6.795376,2e-5));
 assert(r.rng_counter==455830 && x.all_uniforms.size()==120);
 assert(r.rain_events_by_visit == std::vector<int>({2,6,0,2,1}));
 assert(close(r.gross_psn-r.net_psn,r.fol_resp,3e-6));
 printf("PASS_02X_CPP_REFERENCE_MAY nsc %.9f water %.9f net %.9f rng %llu\n",
   r.nsc,r.soil_water,r.net_psn,(unsigned long long)r.rng_counter);
 return 0;
}
