#include <cassert>
#include <cmath>
#include <iostream>
#include "../src/legacy9022/pnet401_hydro_sequence_02m.h"
using namespace pnet401_legacy9022;
static bool eq(float a,float b,float tol=1.e-5f){return std::abs(a-b)<tol;}
int main(){
 // Two layer test with independent hand-calculated 20mm rainfall,
 // 84.5mm drainage and 9mm transpiration: 400mm -> 326.5mm.
 std::vector<HydroSubstep401> v={{10,0,6,1,0.01227f,1,true},
                                {10,0,3,1,0.01227f,1,true}};
 auto x=hydro_sequence_401({.4f,0,0,0,0},1000,1,.5f,.3f,.5f,0,v,{0,1});
 assert(eq(x.last.water,.3265f));
 assert(eq(x.last.leakage,84.5f,0.001f));
 assert(eq(x.last.transp,9.f,0.001f));
 assert(eq(x.last.runoff,0.f));
 assert(!x.capped[0] && !x.capped[1]);
 assert(eq((x.last.water-.4f)*1000.f + x.last.leakage+x.last.transp,20.f,.001f));
 // Cap and back-calculation: 2 mm accessible, but 12.27 mm demanded.
 auto cap=hydro_sequence_401({.002f,0,0,0,0},1000,1,.5f,.3f,1.f,0,
        {{0,0,5000,10,5,0,true}},{0});
 assert(cap.capped[0]);
 assert(eq(cap.last.water,0.f));
 assert(eq(cap.last.transp,2.f));
 assert(eq(cap.gross_step[0],(2.f/.01227f)*5.f,.0003f));
 assert(eq(cap.net_step[0],cap.gross_step[0]-10.f,.0003f));
 // Rain and transpiration must occur sequentially, not independently.
 auto reversed=hydro_sequence_401({.4f,0,0,0,0},1000,1,.5f,.3f,.5f,0,v,{1,0});
 assert(!eq(reversed.last.water,x.last.water,1.e-5f));
 // Saturation: no negative water and runoff increments at porosity.
 auto flood=hydro_sequence_401({.49f,0,0,0,0},1000,1,.5f,.3f,1.f,0,
         {{50,0,0,0,1,1,false}},{0});
 assert(flood.last.runoff>39.9f && flood.last.water<=.5f+1.e-5f);
 // Aboveground runoff stored with the original (historical) mixed units.
 auto stored=hydro_sequence_401({.49f,0,0,0,0},1000,1,.5f,.3f,1.f,40.f,
         {{50,0,0,0,1,1,false}},{0});
 assert(stored.last.surface>0.f);
 assert(stored.last.runoff<flood.last.runoff);
 // Entire root zone frozen: all incoming rain flows to runoff.
 auto frozen=hydro_sequence_401({.4f,0,0,0,0},1000,0,.5f,.3f,.5f,0,
          {{10,0,0,0,1,1,false}},{0});
 assert(eq(frozen.last.water,.4f));
 assert(eq(frozen.last.runoff,10.f));
 // Melt precedes rain and triggers leakage even without a rain event.
 auto melt=hydro_sequence_401({.3f,0,0,0,0},1000,1,.5f,.3f,.5f,0,
       {{0,20,0,0,1,0,false}},{0});
 assert(melt.last.leakage>0.f);
 // Two events drained only once after the group (not after every event).
 auto twice=hydro_sequence_401({.4f,0,0,0,0},1000,1,.5f,.3f,.5f,0,
        {{10,0,0,0,1,2,false}},{0});
 assert(eq(twice.last.leakage,60.f,.001f));
 // Reject duplicate layer IDs and invalid physical inputs.
 bool bad=false;
 try {hydro_sequence_401({.4f,0,0,0,0},1000,1,.5f,.3f,.5f,0,v,{0,0});}
 catch(const std::invalid_argument&){bad=true;}
 assert(bad);
 bad=false;
 try {hydro_sequence_401({.4f,0,0,0,0},1000,1,.5f,.3f,.5f,0,
  {{-1,0,0,0,1,1,false}},{0});}
 catch(const std::invalid_argument&){bad=true;}
 assert(bad);
 std::cout<<"PASS_02M_CPP_ISOLATED: 12 groups of checks\n";
}
