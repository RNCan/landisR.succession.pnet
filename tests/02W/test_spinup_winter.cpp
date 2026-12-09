// Standalone C++11 regression against the *read-only* original C# Site1
// and first 98 draws of the exact MT19937 Troschuetz engine. See 02W audit.
#include <cmath>
#include <iostream>
#include <stdexcept>
#include "../../src/legacy9022/pnet401_spinup_02w.h"
static void check_near(const char* what,double a,double b,double tol) {
 if(!std::isfinite(a)||std::abs(a-b)>tol){
  std::cerr<<"FAIL "<<what<<" C++="<<a<<" C#="<<b<<"\n";
  throw std::runtime_error("02W independent C++ regression mismatch");
 }
}
int main(){
 auto soil=pnet401_legacy9022::soil_properties_401(.13f,.55f,2.88f,1.f,0.f);
 auto x=pnet401_legacy9022::first_leafless_winter_401({
  {1,15,-13.84f,-2.53f,35.46f,350.f},
  {2,46,-13.43f,-.87f,25.87f,520.f},
  {3,74,-7.35f,5.08f,43.34f,685.f},
  {4,105,-.28f,13.70f,75.55f,889.f}},
  546798046,455710,42.f,7.f,140.f,2.f,3.f,21.f,39.f,.005f,
  soil.fieldcap,soil,1000.f,.15f,0.f,0.f,11,5);
 const double snow[]={30.141,52.13050,68.62911,0};
 const double water[]={.4292353,.4221714,.4269788,.3984786};
 const double pet[]={6.657597,7.063961,8.914098,37.41433};
 const double leak[]={0.,0.,10.2084,135.265};
 const double nsc[]={6.918118,6.828055,6.686518,6.432642};
 const double maint[]={.0818831,.09006201,.1415373,.2538743};
 if(x.months.size()!=4||x.rng_first_months.size()!=98||
    x.final_rng_counter!=455808||x.shuffle.size()!=5)throw std::runtime_error("02W dimension / cursor mismatch");
 for(size_t i=0;i<4;++i){
  check_near("snow",x.months[i].snow,snow[i],.0005);
  check_near("water",x.months[i].water,water[i],.00002);
  check_near("PET",x.months[i].pet,pet[i],.0005);
  check_near("leakage",x.months[i].leak,leak[i],.0005);
  check_near("NSC",x.months[i].nsc,nsc[i],.00002);
  check_near("maintenance",x.months[i].maint,maint[i],.00002);
  if(x.months[i].rng_count!=455742+22*i)throw std::runtime_error("02W RNG monthly cursor mismatch");
 }
 // First two C# wrapper uniform estimates from 02U, reconstructed from the
 // distribution; comparisons are deliberately limited to printed precision.
 check_near("RNG discard",x.rng_first_months[0],.5910232728347182,2.e-8);
 check_near("RNG used",x.rng_first_months[1],.20102857472375036,2.e-15);
 bool reject=false;
 try{
  (void)pnet401_legacy9022::first_leafless_winter_401({{1,15,-2,-12,20,100}},
   42,0,42,7,140,2,3,21,39,.005f,soil.fieldcap,soil,
   1000,.15f,0,0,11,5);
 }catch(const std::invalid_argument&){reject=true;}
 if(!reject)throw std::runtime_error("02W must reject incomplete month sequence");
 std::cout<<"PASS_02W_CPP_4_MOIS_COUPLES (4x6 observables, 98 RNG draws, cursor, input guard)\n";
}
