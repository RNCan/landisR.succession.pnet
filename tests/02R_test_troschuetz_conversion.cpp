#include "../src/legacy9022/pnet401_rng_troschuetz_02r.h"
#include "../src/legacy9022/pnet401_rng_trace_02o.h"
#include <cassert>
#include <iostream>
#include <cmath>
#include <vector>
int main(){
  const auto a=pnet401_legacy9022::mt_troschuetz_probe401(5489,100);
  const auto b=pnet401_legacy9022::mt_troschuetz_probe401(546798046,100);
  int evenA=0,evenB=0;
  for(size_t k=0;k<a.uint32_values.size();++k){
     const auto raw=static_cast<uint32_t>(a.uint32_values[k]);
     evenA+=!(raw&1U);
     assert(a.nextdouble[k]==static_cast<double>(raw & 0xfffffffeU)/4294967296.0);
     assert(a.nextdouble[k]>=0. && a.nextdouble[k]<1.);
  }
  for(size_t k=0;k<b.uint32_values.size();++k){
     const auto raw=static_cast<uint32_t>(b.uint32_values[k]);
     evenB+=!(raw&1U);
     assert(b.nextdouble[k]==static_cast<double>(raw & 0xfffffffeU)/4294967296.0);
  }
  assert(evenA==54 && evenB==44); // actual 02Q counts for NextDouble
  const auto full=pnet401_legacy9022::mt_troschuetz_probe401(546798046,700);
  const auto first=pnet401_legacy9022::mt_troschuetz_probe401(546798046,623);
  const auto rest=pnet401_legacy9022::mt_troschuetz_probe401(546798046,77,first.end_state);
  for(int k=0;k<623;++k)assert(first.nextdouble[k]==full.nextdouble[k]);
  for(int k=0;k<77;++k)assert(rest.nextdouble[k]==full.nextdouble[623+k]);
  assert(rest.end_state==full.end_state);
  std::vector<std::vector<int>> bins={{0,1},{2,3},{4}};
  auto trace=pnet401_legacy9022::replay_order_precip_401(bins,4,b.nextdouble);
  assert(trace.ledger.size()==9 && trace.next_raw_cursor==19);
  std::cout<<"PASS_02R_CPP_UNIT; parities="<<evenA<<","<<evenB
           <<"; checkpoint700; 02O replay18"<<std::endl;
}
