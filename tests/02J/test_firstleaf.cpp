#include <iostream>
#include <iomanip>
#include <cmath>
#include <stdexcept>
#include "../../src/legacy9022/pnet401_active.h"
int main(){
 using namespace pnet401_legacy9022;
 auto x=first_foliage_onset(6.432642f,140.f,std::exp(-0.00004f*140.f),
    0.075f,0.45f,0.005f*0.566196f,4.91f,3.f,185.f,0.f,5,5);
 std::cout<<std::setprecision(9)<<"fol="<<x.foliage<<", LAI="<<x.lai_total<<", maint1="<<x.maintenance_first_layer<<"\n";
 if(std::fabs(x.foliage-10.44136f)>2e-5f) return 1;
 if(std::fabs(x.lai_total-0.05644f)>3e-6f) return 2;
 auto c=close_first_active_month(6.432642f,0.f,10.44136f,0.45f,0.396337f,2.848675f);
 std::cout<<"nsc="<<c.nsc_end<<"\n";
 if(std::fabs(c.nsc_end-4.186366f)>2e-5f) return 3;
 auto z=first_foliage_onset(6.f,140.f,0.994f,0.075f,0.45f,0.005f,
     -5.f,3.f,185.f,0.f,5,5);
 if(z.leaf_on || z.foliage!=0.f) return 4;
 auto low=first_foliage_onset(0.1f,140.f,0.99f,0.075f,0.45f,0.005f,
     5.f,3.f,185.f,0.f,5,5);
 if(!(low.foliage>=0.f && low.foliage<=0.1f/0.45f && low.nsc_after_foliage>=0.f)) return 5;
 try{auto bad=first_foliage_onset(1,140,0.99f,0.075f,0.45f,0.005f,5.f,3.f,185.f,0.f,6,5);(void)bad;return 6;}catch(const std::invalid_argument&){}
 std::cout<<"PASS 02J C++ smoke tests\n";
}
