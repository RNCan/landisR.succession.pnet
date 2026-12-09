#include <cmath>
#include <cassert>
#include "../src/legacy9022/pnet401_snow_pet_02n.h"
using namespace pnet401_legacy9022;
int main(){
 auto jan=snow_rain_401(0,-8.185f,35.46f,1,.15f,0.f,0.f,0.f,11);
 assert(std::fabs(jan.snow_after-30.141f)<1.e-4f);
 assert(jan.rain==0.f);
 float pet=potential_evap_401(0,-5.3575);
 assert(std::fabs(pet-6.657597f)<2.e-5f);
 auto soil=soil_properties_401(.13f,.55f,2.88f,1.f,0.f);
 auto evap=evaporate_401(soil.fieldcap,1000.f,1.f,pet,0.f,soil);
 assert(std::fabs(evap.evaporation-6.657597f)<2.e-4f);
 assert(std::fabs(evap.water_after-.4292353f)<2.e-5f);
 auto feb=snow_rain_401(jan.snow_after,-7.15f,25.87f,2,.15f,0.f,0.f,0.f,11);
 assert(std::fabs(feb.snow_after-52.1305f)<1.e-4f);
 auto febpet=potential_evap_401(0,-4.01);
 auto evfeb=evaporate_401(evap.water_after,1000,1,febpet,0,soil);
 assert(std::fabs(evfeb.water_after-.4221714f)<2.e-5f);
 assert(month_days_401(2)==28);
 auto one=event_counts_401(5,{3,1,3,5,5,5,1,4,3,3,4});
 assert(one.size()==5&&one[0]==2&&one[1]==0&&one[2]==4&&one[3]==2&&one[4]==3);
 auto shuffled=shuffle_bin_401({10,11,12},{2,0,0});
 assert((shuffled==std::vector<int>{12,10,11}));
 auto warm=snow_rain_401(50,10,50,5,.15f,.2f,1.5f,.1f,5);
 assert(warm.snow_after==0 && warm.melt==50 && warm.rain>0 && warm.rain_available<50);
 bool bad=false;try{event_counts_401(4,{0});}catch(...){bad=true;}assert(bad);
 return 0;
}
