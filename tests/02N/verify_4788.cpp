#include <iostream>
#include <fstream>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include "package/landisR.succession.pnet/src/legacy9022/pnet401_snow_pet_02n.h"
int main(int argc, char**argv){
 std::ifstream file(argv[1]);
 float snow=0.f;double max_snow=0,max_pet=0;int n=0;
 float t,p,ref_snow,tday,par,ref_pet;
 while(file>>t>>p>>ref_snow>>tday>>par>>ref_pet){
  auto x=pnet401_legacy9022::snow_rain_401(snow,t,p,(n%12)+1,.15f,0.f,0.f,0.f,11);
  snow=x.snow_after;
  max_snow=std::max(max_snow,std::fabs(static_cast<double>(snow)-ref_snow));
  auto pet=pnet401_legacy9022::potential_evap_401(par,tday);
  max_pet=std::max(max_pet,std::fabs(static_cast<double>(pet)-ref_pet));
  ++n;
 }
 std::cout<<"rows="<<n<<" max_snow_delta="<<max_snow<<" max_pet_delta="<<max_pet<<"\n";
 if(n!=4788||max_snow>.002||max_pet>.0002)return 1;
}
