#include <cstdio>
#include <cmath>
#include <vector>
#include "../src/legacy9022/pnet401_spinup_02z.h"
int main(){
 using namespace pnet401_legacy9022;
 auto soil=soil_properties_401(.13f,.55f,2.88f,1.f,0.f);
 std::vector<WinterInput401> w={
 {1,15,-13.84f,-2.53f,35.46f,350.f},
 {2,46,-13.43f,-.87f,25.87f,520.f},
 {3,74,-7.35f,5.08f,43.34f,685.f},
 {4,105,-.28f,13.7f,75.55f,889.f},
 {5,135,4.91f,20.21f,110.41f,996.f},
 {6,166,10.60f,25.32f,129.30f,968.f},
 {7,196,13.16f,27.60f,96.06f,908.f},
 {8,227,12.06f,26.00f,112.18f,816.f},
 {9,258,7.58f,21.21f,92.83f,692.f},
 {10,288,2.61f,15.54f,59.78f,510.f},
 {11,319,-4.17f,5.90f,61.27f,318.f},
 {12,349,-10.02f,-.53f,4054.f,287.f}
 };
 SpringInputs401 sp={375.f,.075f,.00004f,.45f,185.f,0.f,205.f,-.15f,.5f,
      1.6f,5.3f,21.5f,.05f,2.f,111.f,147.f,5.f,3.f,1,400};
 auto x=first_annual_401(w,546798046u,455710,42,7,140,2,3,21,39,.005f,
        soil,1000,.15f,.1f,0,1.f,11,5,sp,.5f,.02f,.01f,.05f,.33f);
 if(x.autumn.size()!=3||x.all_uniforms.size()!=274||x.final_rng_counter!=455984)return 1;
 const float water[]={.4084286f,.4265416f,.4191393f};
 const float nsc[]={24.83366f,24.67738f,6.86894f};
 const float pet[]={27.46428f,9.351346f,7.402216f};
 const float leaks[]={23.79838f,23.72667f,0.f};
 const float fol[]={5.220682f,5.220682f,5.220682f};
 const float snowpack[]={0.f,8.44432f,3454.344f};
 const float interception[]={.336447f,.144664f,0.f};
 const float par[]={502.8545f,0.f,0.f};
 for(int i=0;i<3;++i){
  const auto& z=x.autumn[(size_t)i];
  printf("%d NSC %.9f WATER %.9f FOL %.9f PET %.9f EVAP %.9f LEAK %.9f PAR %.6f LAI %.9f RNG %llu\n",
   10+i,z.nsc,z.soil_water,z.foliage,z.pet,z.evaporation,z.leakage,
   z.par_out,z.lai,(unsigned long long)z.rng_counter);
  if(std::fabs(z.nsc-nsc[i])>2e-5f ||std::fabs(z.soil_water-water[i])>2e-6f||
   std::fabs(z.pet-pet[i])>5e-4f||std::fabs(z.leakage-leaks[i])>5e-4f||
   std::fabs(z.foliage-fol[i])>2e-5f ||
   std::fabs(z.snow-snowpack[i])>5e-4f ||
   std::fabs(x.autumn_interception[i]-interception[i])>3e-5f ||
   std::fabs(z.par_out-par[i])>5e-4f ||
   z.rng_counter!=455940u+22u*i){
    puts("FAIL_02Z_CPP_REFERENCE");return 2;
  }
 }
 printf("FIN BIOMASS %.9f AGE %d LEAFFALL %.9f TURNOVER %.9f ALLOC %.9f\n",
 x.final_biomass,x.final_age,x.autumn_leaf_fall[0],x.autumn_wood_turnover[2],x.autumn_allocation[2]);
 if(x.final_age!=2 ||std::fabs(x.autumn_wood_turnover[2]-1.86f)>1e-5f ||
  std::fabs(x.final_biomass-155.f)>2.f)return 3;
 puts("PASS_02Z_CPP_FIRST_YEAR");return 0;
}
