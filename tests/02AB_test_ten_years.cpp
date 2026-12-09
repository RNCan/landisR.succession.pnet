#include <cstdio>
#include <cmath>
#include <vector>
#include <fstream>
#include <sstream>
#include <string>
#include <array>
#include "../src/legacy9022/pnet401_spinup_02ab.h"
int main(){
using namespace pnet401_legacy9022;
auto soil=soil_properties_401(.13f,.55f,2.88f,1.f,0.f);
std::vector<WinterInput401> wx={
{1,15,-13.84f,-2.53f,35.46f,350.f},{2,46,-13.43f,-.87f,25.87f,520.f},
{3,74,-7.35f,5.08f,43.34f,685.f},{4,105,-.28f,13.7f,75.55f,889.f},
{5,135,4.91f,20.21f,110.41f,996.f},{6,166,10.60f,25.32f,129.30f,968.f},
{7,196,13.16f,27.60f,96.06f,908.f},{8,227,12.06f,26.00f,112.18f,816.f},
{9,258,7.58f,21.21f,92.83f,692.f},{10,288,2.61f,15.54f,59.78f,510.f},
{11,319,-4.17f,5.90f,61.27f,318.f},{12,349,-10.02f,-.53f,4054.f,287.f}};
const auto baseline=wx;
for(int year=1652;year<=1660;++year){
  for(int m=1;m<=12;++m){
    auto x=baseline[(size_t)m-1];
    if ((year%4==0 && (year%100!=0 || year%400==0)) && m>2)++x.doy;
    wx.push_back(x);
  }
}
if(wx.size()!=120){puts("FAIL_02AB_WEATHER_LENGTH");return 3;}
SpringInputs401 sp={375.f,.075f,.00004f,.45f,185.f,0.f,205.f,-.15f,.5f,
      1.6f,5.3f,21.5f,.05f,2.f,111.f,147.f,5.f,3.f,1,400};
auto z=ten_years_401(wx,546798046u,455710,42,7,140,2,3,21,39,.005f,
        soil,1000,.15f,.1f,0,1.f,11,5,sp,.5f,.02f,.01f,.05f,.33f);
std::ifstream file("02AA/reference_1652_Csharp.csv");
if(!file){puts("FAIL_02AB_REFERENCE_MISSING");return 5;}
std::string line;
std::getline(file,line);
const double tol[]={0.,.001,2e-6,5e-4,5e-4,5e-4,5e-4,2e-5,2e-5,2e-5,
  1e-6,1e-6,2e-5,2e-5,2e-5,2e-5,3e-5,0,0,0,5e-4};
for(int i=0;i<12;++i){auto const &x=z.continued[i];
  if(!std::getline(file,line)){puts("FAIL_02AB_REFERENCE_SHORT");return 6;}
  std::stringstream ss(line);
  std::vector<double> ref;
  std::string cell;
  while(std::getline(ss,cell,','))ref.push_back(std::stod(cell));
  if(ref.size()!=21){puts("FAIL_02AB_REFERENCE_COLUMNS");return 7;}
  const double root=std::nearbyint(.33f*z.continued_biomass[(size_t)i]);
  const double wood=std::nearbyint(.67f*z.continued_biomass[(size_t)i]);
  const double v[]={double(i+1),x.snow,x.soil_water,x.pet,x.evaporation,
    x.leakage,x.runoff,x.maintenance,x.nsc,x.foliage,x.lai,x.frad,
    x.net_psn,x.gross_psn,x.fol_resp,x.transpiration,
    z.continued_interception[(size_t)i],double(z.continued_age[(size_t)i]),root,wood,x.par_out};
  for(size_t k=0;k<21;++k){
    if(!std::isfinite(v[k])||std::fabs(v[k]-ref[k])>tol[k]){
       printf("FAIL_02AB_MONTH_%d_COL_%zu Pred=%.12f Ref=%.12f Tol=%.7f\n",
            i+1,k,v[k],ref[k],tol[k]);return 10;
    }
  }

 printf("%02d water %.8f snow %.4f leak %.6f runoff %.5f pet %.5f evap %.5f net %.6f transp %.6f NSC %.6f fol %.6f lai %.6f frad %.7f biomass %.6f age %d rng %llu\n",i+1,x.soil_water,x.snow,x.leakage,x.runoff,x.pet,x.evaporation,x.net_psn,x.transpiration,x.nsc,x.foliage,x.lai,x.frad,z.continued_biomass[i],z.continued_age[i],(unsigned long long)x.rng_counter);
}
if(z.year1.final_rng_counter!=455984ull || z.final_rng_cursor!=458360ull ||
   z.continued_uniforms.size()!=2376 || z.year1.all_uniforms.size()!=274 ||
   z.final_age!=11 || z.continued.size()!=108 || z.continued_biomass[0]!=z.year1.final_biomass ||
   std::fabs(z.continued[0].nsc-6.777788f)>2e-5f ||
   std::fabs(z.continued[11].nsc-7.642218f)>2e-5f){
      puts("FAIL_02AB_BOUNDARY_OR_RNG");return 11;
}
if(std::fabs(z.final_biomass-435.279999f)>1.e-3f ||
   std::fabs(z.final_nsc-18.888721f)>2.e-4f){
   printf("FAIL_02AB_FINAL_ANCHOR: biomass %.9f nsc %.9f\n",z.final_biomass,z.final_nsc);return 12;
}
for(int k=0;k<108;++k){
 const auto &v=z.continued[(size_t)k];
 const uint64_t expected=455984ull+22ull*(uint64_t)(k+1);
 if(v.rng_counter!=expected || z.continued_age[(size_t)k]!=(2+k/12+((k%12)==11)) ||
    !std::isfinite(v.nsc)||!std::isfinite(v.soil_water)||!std::isfinite(v.net_psn)){
    printf("FAIL_02AB_MONTH_%d_CHECKPOINT\n",k+1);return 13;
 }
}
printf("02AB terminal: age %d biomass %.9f NSC %.9f water %.9f snow %.9f rng %llu uniforms %zu\n",
 z.final_age,z.final_biomass,z.final_nsc,z.final_water,z.final_snow,
 (unsigned long long)z.final_rng_cursor,z.continued_uniforms.size());
puts("PASS_02AB_CPP_10_YEARS_120_MONTHS");return 0;
}
