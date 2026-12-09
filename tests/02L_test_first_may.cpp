#include <iostream>
#include <cmath>
#include <iomanip>
#include "../src/legacy9022/pnet401_soil_canopy_02l.h"
#include "../src/legacy9022/pnet401_psn_02k.h"
int main() {
  using namespace pnet401_legacy9022;
  auto soil=soil_properties_401(.13f,.55f,2.88f,1.f,0.f);
  const float ph=pressure_head_401(.3914647f,soil);
  float fol=10.44136f;
  auto lai=lai_layers(fol,185.f,0.f,5);
  auto can=canopy_sequence_401(996.f,375.f,lai,{.5f,.5f,.5f,.5f,.5f},
        {205.f,205.f,205.f,205.f,205.f},{-.15f,-.15f,-.15f,-.15f,-.15f},{0,1,2,3,4});
  float frad=0;for(float x:can.frad)frad+=x/5.f;
  auto psn=first_may_psn(fol, .05643981f,frad,ph,1,450,5.f,
   111.f,147.f,1.6f,5.3f,21.5f,.05f,2.f,3.f,21.f,39.f,
   4.91f,20.21f,375.f,2.f,135,42.0,1.f,1000.f,5);
  std::cout<<std::setprecision(9)<<"mean_fRad="<<frad<<"; PH="<<ph<<"; NetPsn="<<psn.net_psn<<"; GrossPsn="<<psn.gross_psn<<"; Transpiration="<<psn.transpiration<<"\n";
  return std::fabs(psn.net_psn-5.457684f)<5e-4 &&
         std::fabs(psn.gross_psn-6.081144f)<5e-4 &&
         std::fabs(psn.transpiration-1.373734f)<5e-4 ? 0:1;
}
