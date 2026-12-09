#include <iostream>
#include <cmath>
#include <vector>
#include <stdexcept>
#include "../src/legacy9022/pnet401_soil_canopy_02l.h"
int main() {
 using namespace pnet401_legacy9022;
 auto clay=soil_properties_401(.13f,.55f,2.88f,1.f,0.f);
 if(std::fabs(pressure_head_401(.4292353f,clay)-3.99f)>1e-5) return 1;
 if(std::fabs(pressure_head_401(.3914647f,clay)-13.49f)>1e-5) return 2;
 std::vector<float> lai(5, .05643981f/5.f), k(5,.5f),h(5,205.f),c(5,-.15f);
 auto seq=canopy_sequence_401(996.f,375.f,lai,k,h,c,{0,1,2,3,4});
 float avg=0;for(float x:seq.frad) avg+=x/5.f;
 if(std::fabs(avg-.8303191f)>2e-7) { std::cout<<avg<<"\n";return 3;}
 if(seq.par_final>=996.f) return 4;
 auto r=cohort_rain_401(.4f,10.f,2,1000.f,1.f,clay.porosity,clay.fieldcap,1.f,0.f,0.f);
 if(r.water<0.f || r.water>clay.porosity+1e-4f || r.runoff<0.f) return 5;
 if(std::fabs((r.water-.4f)*1000.f + r.leakage+r.runoff-20.f)>1e-3) return 6;
 try {canopy_sequence_401(996,375,lai,k,h,c,{0,0,1,2,3});return 7;}catch(const std::invalid_argument&) {}
 try {cohort_rain_401(.4f,10.f,-1,1000,1,clay.porosity,clay.fieldcap,1,0,0);return 8;}catch(const std::invalid_argument&) {}
 std::cout << "PASS_02L_STANDALONE: pressure=3.99/13.49; frad="<<avg<<"; par_final="<<seq.par_final<<"; rain_water="<<r.water<<"\n";
}
