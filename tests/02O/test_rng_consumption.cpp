#include "../../src/legacy9022/pnet401_rng_trace_02o.h"
#include <iostream>
#include <cassert>
#include <stdexcept>
#include <numeric>
using namespace pnet401_legacy9022;
bool fails(const std::vector<std::vector<int>>& bins,int ev,const std::vector<double>& u,int p=1){
 try { (void)replay_order_precip_401(bins,ev,u,p);return false;}
 catch(const std::exception&){return true;}
}
int main(){
 std::vector<double> choices={.2,.99,.01,.7,.5,.1,.4,.8,.2};
 std::vector<double> uniforms;for(double u:choices){uniforms.push_back(.93);uniforms.push_back(u);}
 const auto r=replay_order_precip_401({{0,1},{2,3},{4}},4,uniforms);
 assert((r.cohort_order==std::vector<int>{4,2,3,0,1}));
 assert((r.bin_order==std::vector<int>{2,1,1,0,0}));
 assert((r.rain_draws==std::vector<int>{1,3,5,2}));
 assert((r.events_per_sublayer==std::vector<int>{1,1,1,0,1}));
 assert((r.events_by_cohort==std::vector<int>{0,1,1,1,1}));
 assert(r.ledger.size()==9 && r.next_raw_cursor==19 && r.first_raw_cursor==1);
 assert(r.ledger.front().raw_position_first==1 && r.ledger[4].raw_position_first==9);
 assert(r.ledger.back().raw_position_first==17);
 assert(r.ledger[5].phase=="PrecipEvents" && r.ledger[4].phase=="GetRandomRange");
 assert(r.ledger[0].unused_u==.93 && r.ledger[0].used_u==.2);
 assert(fails({{0,1},{2,3},{4}},4,std::vector<double>(uniforms.begin(),uniforms.end()-1)));
 assert(fails({{0,1},{1,2},{3}},4,uniforms));
 assert(fails({{0},{2},{3}},4,uniforms));
 assert(fails({{}, {1}},2,uniforms));
 assert(fails({{0}},0,uniforms));
 assert(fails({{0}},1,{1.,.5,.5,.5}));
 assert(fails({{0}},1,{.1,-.1,.3,.4}));
 assert(fails({{0}},1,{.1,.5,.2,.7},5));
 std::vector<double> more=uniforms;
 more.insert(more.end(),{.45,.6,.7,.05});
 const auto continuation=replay_order_precip_401({{0}},1,more,19);
 assert(continuation.first_raw_cursor==19 && continuation.next_raw_cursor==23);
 assert(continuation.ledger.size()==2 && continuation.rain_draws[0]==1);
 const auto again=replay_order_precip_401({{0,1},{2,3},{4}},4,more,1);
 assert(again.cohort_order==r.cohort_order && again.next_raw_cursor==r.next_raw_cursor);
 const auto single=replay_order_precip_401({{0}},2,{.05,0.0,.1,.999999,.3,.9});
 assert(single.next_raw_cursor==7 && single.rain_draws[0]==1 && single.rain_draws[1]==1);
 std::cout<<"PASS 02O raw-uniform deterministic consumption and order (22 assertions)\n";
}
