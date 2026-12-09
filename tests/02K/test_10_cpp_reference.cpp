#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include "pkg/landisR.succession.pnet/src/legacy9022/pnet401_psn_02k.h"
int main(int argc, char**argv) {
 if(argc!=2) return 2;
 std::ifstream f(argv[1]);std::string line;std::getline(f,line);
 int n=0;double maxerr[4]={0.,0.,0.,0.};
 while(std::getline(f,line)) {
 std::stringstream ss(line);std::string cell;std::vector<std::string> v;
 while(std::getline(ss,cell,',')) v.push_back(cell);
 if(v.size()!=18) {std::cerr<<v.size()<<" columns\n";return 2;}
 auto num=[&](int i){return std::stof(v.at(i));};
 auto r=pnet401_legacy9022::first_may_psn(num(2),num(3),num(4),num(5),1,450,5.f,
 num(6),num(7),num(8),num(9),num(10),0.05f,2.f,
 num(11),num(12),num(13),4.91f,20.21f,375.f,2.f,135,42.0,
 1.f,1000.f,5);
 float pred[]={r.net_psn,r.gross_psn,r.fol_resp,r.transpiration};
 for(int j=0;j<4;++j) maxerr[j]=std::max(maxerr[j],std::abs(double(pred[j])-double(num(14+j))));
 n++;
 }
 std::cout<<"n="<<n<<" maxabs net/gross/folresp/transp: ";
 for(double e:maxerr)std::cout<<e<<" ";std::cout<<"\n";
 if(n!=10) return 4;
 for(double e:maxerr)if(e>3e-4)return 3;
 return 0;
}
