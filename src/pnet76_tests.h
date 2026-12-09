#pragma once
#include "pnet76_stress.h"
#include "pnet02ac_phenologie_v35.h"
#include "pnet02ac_allocation_v35.h"
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
inline std::vector<std::pair<std::string,bool>> stress_tests_v76(){std::vector<std::pair<std::string,bool>> result;auto test=[&](bool x,const char* name){result.emplace_back(name,x);};
 auto e=pnet76::extreme({-4,-8,-8,2},1.f,true);test(e.month==1,"first minimum");test(e.temperature==-11,"winter sigma");test(pnet76::cold(e,-10,1),"cold threshold");test(!pnet76::cold(e,-11,1),"strict threshold");test(!pnet76::cold(e,-10,2),"single month");test(!pnet76::cold(pnet76::extreme({-30},0,false),0,0),"spinup immunity");test(pnet76::marker(-8.185f,0)==-9,"floor negative");test(pnet76::marker(-8.185f,1)==-12,"floor with sigma");
 pnet02ac_v32::Input p{1,0,true,true,true,true,false,10,5,100,1,.25f,-5,0,0};auto ph=pnet02ac_v32::predict(p);test(ph.branch==3,"cold branch");test(ph.nsc==0,"cold NSC");test(!ph.leaf_on,"cold leaf off");test(ph.foliage==0&&ph.litter==10,"cold total foliage to litter");
 pnet02ac_v31::Input a{6,true,true,true,false,10,100,100,1,.1f,.1f,.5f,1,.75f};auto x=pnet02ac_v31::predict(a);test(x.branch==2,"June");test(x.foliage==2.5f,"75 percent reduction");test(!x.first_defol,"once flag");a.first_defol=false;a.foliage=x.foliage;test(pnet02ac_v31::predict(a).foliage==2.5f,"no repeat June");a.month=7;auto y=pnet02ac_v31::predict(a);test(y.branch==3,"deciduous refoliation");test(y.foliage==7.f,"70 percent ideal foliage");test(y.nsc==96.5f,"95 percent cost");test(!y.first_alloc,"once allocation");a.tofol=.25f;auto z=pnet02ac_v31::predict(a);test(z.branch==4,"conifer cost");test(z.foliage==2.5f&&z.nsc==99.5f,"conifer no refoliation");a.tofol=1;a.defolprop=.59f;test(pnet02ac_v31::predict(a).branch==4,"weak deciduous defoliation");a.defolprop=0;test(pnet02ac_v31::predict(a).branch==5,"normal allocation");a.leaf_on=false;test(pnet02ac_v31::predict(a).branch==0,"dormant");test(pnet76::validate_defol(0)==0&&pnet76::validate_defol(1)==1,"valid range");try{pnet76::validate_defol(1.1f);test(false,"invalid range");}catch(const std::invalid_argument&){test(true,"invalid range");}
 return result;}
