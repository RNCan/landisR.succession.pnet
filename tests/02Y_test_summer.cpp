#include <cstdio>
#include <cmath>
#include <vector>
#include "../src/legacy9022/pnet401_spinup_02y.h"
int main(){
 using namespace pnet401_legacy9022;
 auto soil=soil_properties_401(.13f,.55f,2.88f,1.f,0.f);
 std::vector<WinterInput401> w={{1,15,-13.84f,-2.53f,35.46f,350.f},
 {2,46,-13.43f,-.87f,25.87f,520.f},{3,74,-7.35f,5.08f,43.34f,685.f},
 {4,105,-.28f,13.7f,75.55f,889.f},{5,135,4.91f,20.21f,110.41f,996.f},
 {6,166,10.60f,25.32f,129.30f,968.f}, {7,196,13.16f,27.60f,96.06f,908.f},
 {8,227,12.06f,26.00f,112.18f,816.f},{9,258,7.58f,21.21f,92.83f,692.f}};
 SpringInputs401 s={375.f,.075f,.00004f,.45f,185.f,0.f,205.f,-.15f,.5f,
 1.6f,5.3f,21.5f,.05f,2.f,111.f,147.f,5.f,3.f,1,400};
 auto x=first_summer_401(w,546798046u,455710,42,7,140,2,3,21,39,.005f,
        soil,1000,.15f,.1f,0,1.f,11,5,s);
 auto close=[](float a,float b,float t){return std::fabs(a-b)<=t;};
 const float ref_nsc[]={11.871360f,16.590440f,21.136000f,25.115350f};
 const float ref_water[]={.38865313f,.38937002f,.39342263f,.40024766f};
 const float ref_net[]={5.661611f,5.405906f,5.152302f,4.402668f};
 const float ref_leak[]={82.59360f,46.56348f,63.56203f,48.91708f};
 if(x.summer.size()!=4||x.all_uniforms.size()!=208||x.final_rng_counter!=455918)
   return 1;
 for(int i=0;i<4;++i){
   const auto& v=x.summer[(size_t)i];
   if(!close(v.nsc,ref_nsc[i],2e-5f)||!close(v.soil_water,ref_water[i],2e-6f)||
      !close(v.net_psn,ref_net[i],2e-5f)||!close(v.leakage,ref_leak[i],5e-4f)||
      v.rng_counter!=455852u+(uint64_t)i*22ull) return 2;
 }
 printf("PASS_02Y_CPP_NINE_MONTHS\n");
 printf("MAY NSC %.9f WATER %.9f RNG %llu\n", x.spring.may.nsc,x.spring.may.soil_water,
   (unsigned long long)x.spring.may.rng_counter);
 for(size_t i=0;i<x.summer.size();++i){
   const auto& a=x.summer[i];
   printf("%d NSC %.9f WATER %.9f NET %.9f GROSS %.9f FOLRESP %.9f TRANSP %.9f LEAK %.9f EVAP %.9f PET %.9f PAR %.7f RNG %llu\n",
          (int)i+6,a.nsc,a.soil_water,a.net_psn,a.gross_psn,a.fol_resp,
          a.transpiration,a.leakage,a.evaporation,a.pet,a.par_out,
          (unsigned long long)a.rng_counter);
 }
 return 0;
}
