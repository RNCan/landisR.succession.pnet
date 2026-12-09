#include "../src/legacy9022/pnet401_rng_mt_candidate_02p.h"
#include "../src/legacy9022/pnet401_rng_trace_02o.h"
#include <iostream>
#include <cassert>
#include <cmath>
#include <stdexcept>
int main() {
 const auto seed5489=pnet401_legacy9022::mt_probe401(5489.0,10);
 const double golden[]={3499211612.,581869302.,3890346734.,3586334585.,545404204.,4161255391.,3922919429.,949333985.,2715962298.,1323567403.};
 for(size_t i=0;i<10;++i) assert(seed5489.uint32_values[i]==golden[i]);
 const auto all=pnet401_legacy9022::mt_probe401(546798046.,100);
 auto a=pnet401_legacy9022::mt_probe401(546798046.,45);
 auto b=pnet401_legacy9022::mt_probe401(546798046.,55,a.end_state);
 for(int i=0;i<45;++i)assert(a.uint32_values[i]==all.uint32_values[i]);
 for(int i=0;i<55;++i)assert(b.uint32_values[i]==all.uint32_values[45+i]);
 auto from=pnet401_legacy9022::mt_probe401(546798046.,18);
 std::vector<std::vector<int>> bins={{0,1},{2,3},{4}};
 auto traced=pnet401_legacy9022::replay_order_precip_401(bins,4,from.uniforms);
 assert(traced.next_raw_cursor==19 && traced.ledger.size()==9);
 bool rejected=false;
 try{pnet401_legacy9022::mt_probe401(-1,10);}catch(const std::invalid_argument&){rejected=true;}
 assert(rejected);
 rejected=false;
 try{pnet401_legacy9022::mt_probe401(1,2,"not a checkpoint");}catch(const std::invalid_argument&){rejected=true;}
 assert(rejected);
 std::cout << "PASS_02P_CANDIDAT_MT19937: golden10, checkpoint100, replay02O18, inputs" << std::endl;
}
