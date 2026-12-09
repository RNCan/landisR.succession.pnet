#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <iostream>
#include <cmath>
#include <algorithm>
#include "../src/legacy9022/pnet401_soil_canopy_02l.h"
int main(int argc,char **argv) {
 if(argc!=2) return 1;
 std::ifstream f(argv[1]);if(!f) return 2;
 auto clay=pnet401_legacy9022::soil_properties_401(.13f,.55f,2.88f,1.f,0.f);
 std::string line;std::getline(f,line);
 unsigned count=0;double maxdiff=0;int bad=0;
 while(std::getline(f,line)) {
  std::stringstream ss(line);std::string s;int col=0;float water=-1,head=-1;
  while(std::getline(ss,s,',')) {if(col==21) water=std::stof(s);if(col==22) head=std::stof(s);++col;}
  if(water<0 || head<0) return 3;
  float h=pnet401_legacy9022::pressure_head_401(water,clay);
  double delta=std::fabs(h-head);maxdiff=std::max(maxdiff,delta);bad+=(delta>2e-5);count++;
 }
 std::cout<<"rows="<<count<<"; failed="<<bad<<"; maxabs="<<maxdiff<<"\n";
 return count==4788 && bad==0 ? 0:4;
}
