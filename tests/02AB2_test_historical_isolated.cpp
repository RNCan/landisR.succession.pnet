#include <cstdio>
#include <cmath>
#include <vector>
#include <cstdint>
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
for(int year=1652;year<=1999;++year){
  for(int m=1;m<=12;++m){
    auto x=baseline[(size_t)m-1];
    if ((year%4==0 && (year%100!=0 || year%400==0)) && m>2)++x.doy;
    wx.push_back(x);
  }
}

 if(wx.size()!=349u*12u){puts("FAIL_HISTORICAL_LENGTH");return 2;}
 SpringInputs401 sp={375.f,.075f,.00004f,.45f,185.f,0.f,205.f,-.15f,.5f,
      1.6f,5.3f,21.5f,.05f,2.f,111.f,147.f,5.f,3.f,1,400};
 auto z=historical_isolated_401(wx,546798046u,455710,42,7,140,2,3,21,39,.005f,
        soil,1000,.15f,.1f,0,1.f,11,5,sp,.5f,.02f,.01f,.05f,.33f);
 const size_t n=349u*12u-12u;
 const uint64_t expected=455984ull+22ull*(uint64_t)n;
 if(z.continued.size()!=n || z.continued_age.size()!=n ||
    z.continued_uniforms.size()!=n*22u || z.final_age!=350 ||
    z.final_rng_cursor!=expected){
    printf("FAIL_LEN_AGE_RNG: n=%zu, age=%d, cursor=%llu expected=%llu\n",
      z.continued.size(),z.final_age,
      (unsigned long long)z.final_rng_cursor,(unsigned long long)expected);return 3;
 }
 for(size_t k=0;k<n;++k){
    const auto &v=z.continued[k];
    const int yr=1652+(int)k/12;
    if(v.rng_counter!=455984ull+22ull*(uint64_t)(k+1) ||
       z.continued_age[k]!=(2+(int)k/12+((k%12)==11)) ||
       !std::isfinite(v.soil_water) || !std::isfinite(v.nsc) ||
       !std::isfinite(v.net_psn) || !std::isfinite(z.continued_biomass[k])){
      printf("FAIL_CHECKPOINT k=%zu year=%d water=%g nsc=%g biomass=%g\n",
         k,yr,(double)v.soil_water,(double)v.nsc,(double)z.continued_biomass[k]);return 4;
    }
 }
 if(std::fabs(z.continued_biomass[107]-435.279999f)>1e-3f ||
    std::fabs(z.continued[107].nsc-18.888721f)>2e-4f){
    puts("FAIL_02AB1_FIRST_10_YEARS_REGRESSION");return 5;
 }
 printf("LONG_ISOLATED: 1651-1999 349 years, %zu continued months, age %d, biomass %.9g, NSC %.9g, water %.9g, cursor %llu, RNG draws %zu\n",
   n,z.final_age,(double)z.final_biomass,(double)z.final_nsc,(double)z.final_water,
   (unsigned long long)z.final_rng_cursor,z.continued_uniforms.size());
 puts("PASS_02AB2_CPP_ISOLATED_349_YEARS_NO_CSHARP_ORACLE");return 0;
}
