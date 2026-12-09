#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <vector>
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <iomanip>
#include "../../src/legacy9022/pnet401_active.h"
#include "../../src/legacy9022/pnet401_monthly.h"
using namespace std;
int main(int argc,char** argv){
 if(argc!=2) return 3;
 ifstream input(argv[1]);if(!input) return 4;
 string line;getline(input,line);int n=0;
 double maxFol=0,maxLai=0,maxClose=0,maxMaint=0,maxResp=0;
 while(getline(input,line)) {
  if(line.empty()) continue;
  stringstream ss(line); vector<string> a;string x;
  while(getline(ss,x,',')) a.push_back(x);
  if(a.size()!=18) throw runtime_error("Expected 18 CSV fields");
  auto d=[&](int i)->float {return (float)std::stod(a.at(i));};
  auto climate=pnet401_legacy9022::climate_factors(135,42,d(15),d(16),d(11),d(12),d(13),2.f,.005f);
  float act=std::exp(-d(14)*140.f);
  auto may=pnet401_legacy9022::first_foliage_onset(d(1),140.f,act,d(8),.45f,climate.maint_resp_coefficient,
            d(15),d(11),d(9),d(10),5,5);
  auto close=pnet401_legacy9022::close_first_active_month(d(1),0.f,may.foliage,.45f,d(6),d(7));
  maxFol=max(maxFol,(double)fabs(may.foliage-d(4)));
  maxLai=max(maxLai,(double)fabs(may.lai_total-d(5)));
  maxClose=max(maxClose,(double)fabs(close.nsc_end-d(2)));
  maxMaint=max(maxMaint,(double)fabs(5.f*may.maintenance_first_layer-d(6)));
  maxResp=max(maxResp,(double)fabs(climate.ft_resp_weighted-d(17)));
  if(!may.leaf_on) throw runtime_error("May is not leaf-on");
  ++n;
 }
 std::cout<<std::setprecision(10)<<"Cohortes "<<n<<"; max |Fol|="<<maxFol
  <<"; max |LAI|="<<maxLai<<"; max |NSC closure|="<<maxClose
  <<"; max |Maint|="<<maxMaint<<"; max |fTempResp|="<<maxResp<<"\n";
 if(n!=10||maxFol>=2e-5||maxLai>=3e-6||maxClose>=2e-5||
    maxMaint>=4e-6||maxResp>=3e-6) return 1;
 std::cout<<"PASS 02J C++ vs C# May 10 cohorts: Foliage, LAI, maintenance, carbon closure\n";
}
