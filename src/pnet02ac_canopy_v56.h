#pragma once
#include <vector>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <limits>
#include <cstdint>
namespace pnet56 {
inline float mean(const std::vector<float>& v) {if(v.empty()) throw std::runtime_error("empty average"); double s=0; for(float x:v) s+=x; return static_cast<float>(s/v.size());}
inline float allocation(float lo,float hi,float shape,const std::vector<float>& season) {if(season.empty())return lo; float p=static_cast<float>(std::pow(static_cast<double>(mean(season)),static_cast<double>(shape))); return lo+(hi-lo)*p;}
inline double key(float biomass,int i,int imax) {if(imax<=0||i<1||i>imax||!std::isfinite(biomass)||biomass<0)throw std::runtime_error("invalid canopy key inputs"); const double rounded=std::nearbyint(static_cast<double>(biomass)); if(rounded>std::numeric_limits<int>::max())throw std::runtime_error("biomass overflow"); return static_cast<double>((static_cast<float>(i)/static_cast<float>(imax))*static_cast<float>(static_cast<int>(rounded)));}
inline double jitter(double k,double u) {return k+1e-10*2.0*(u-0.5);}
inline int discrete(double used,int lo,int hi) {if(lo>hi||!std::isfinite(used)||used<lo||used>static_cast<double>(hi)+1)throw std::runtime_error("invalid discrete draw");return std::min(static_cast<int>(used),hi);}
inline std::uint32_t dev(const std::vector<double>& x,int a,int b) {if(a<0||b<=a||b>static_cast<int>(x.size()))throw std::runtime_error("invalid bin slice"); double s=0; for(int i=a;i<b;++i)s+=x[i]; double av=s/(b-a);return static_cast<std::uint32_t>(std::max(std::fabs(x[b-1]-av),std::fabs(x[a]-av)));}
inline bool next(std::vector<int>& p,int n) {for(int j=static_cast<int>(p.size())-1;j>=0;--j){int max=n-static_cast<int>(p.size())+j-1;if(p[j]<max){++p[j]; for(int k=j+1;k<static_cast<int>(p.size());++k)p[k]=p[k-1]+1; return true;}}return false;}
// Exact minimax partition via suffix dynamic programming. C# scans partitions in
// lexicographic order, compares uint deviations as float, and stops on the LAST
// candidate's deviation (not the optimum). Multi-bin objective excludes key n-1.
// Every slice is accumulated left-to-right, as in dev(), not by prefix subtraction.
inline std::vector<std::vector<int>> rawbins(const std::vector<double>& x,int imax,int threshold,int maxlayers) {
 const int n=static_cast<int>(x.size());
 if(n==0)return {};
 if(imax<1||n%imax||threshold<0||maxlayers<1||!std::is_sorted(x.begin(),x.end()))throw std::runtime_error("invalid raw bin inputs");
 std::vector<int> bestp;
 auto last=dev(x,0,n);
 float best=static_cast<float>(last);
 const int limit=std::min(maxlayers,n/imax);
 if(last>=static_cast<unsigned>(threshold)&&limit>=2){
  // Common two-layer case: evaluate only the original one-cut candidates.
  // Build the quadratic slice table only when the historical stopping rule
  // actually requests a third or higher layer count.
  for(int b=1;b<n-1;++b){
   last=std::max(dev(x,0,b),dev(x,b,n-1));
   if(static_cast<float>(last)<best){best=static_cast<float>(last);bestp={b};}
  }
 }
 if(last>=static_cast<unsigned>(threshold)&&limit>=3){
  const int m=n-1;
  // Triangular matrix of float-rounded objective costs on [a,b).
  std::vector<std::vector<float>> cost(m);
  for(int a=0;a<m;++a){
   cost[a].resize(m-a);
   double sum=0;
   for(int b=a+1;b<=m;++b){
    sum+=x[b-1];double av=sum/(b-a);
    cost[a][b-a-1]=static_cast<float>(static_cast<std::uint32_t>(std::max(std::fabs(x[b-1]-av),std::fabs(x[a]-av))));
   }
  }
  auto at=[&](int a,int b){return cost[a][b-a-1];};
  const float inf=std::numeric_limits<float>::infinity();
  std::vector<std::vector<float>> dp(1,std::vector<float>(m+1,inf));
  dp[0][m]=0;
  for(int k=1;k<=limit;++k){
   if(k>m)throw std::runtime_error("invalid bin slice");
   dp.emplace_back(m+1,inf);
   if(k==1){for(int a=0;a<m;++a)dp[k][a]=at(a,m);continue;}
   for(int a=m-k;a>=0;--a){
    float v=inf;
    for(int b=a+1;b<=m-k+1;++b)v=std::min(v,std::max(at(a,b),dp[k-1][b]));
    dp[k][a]=v;
   }
   const float opt=dp[k][0];
   if(k>=3&&opt<best){
    // Earliest feasible lexicographic path at the GLOBAL optimum. Selecting
    // local suffix optima alone can break ties when a preceding slice dominates.
    std::vector<int> p;int a=0;
    for(int left=k;left>1;--left){
     int b=a+1;
     for(;b<=m-left+1;++b)if(at(a,b)<=opt&&dp[left-1][b]<=opt)break;
     if(b>m-left+1)throw std::runtime_error("canopy DP reconstruction");
     p.push_back(b);a=b;
    }
    best=opt;bestp=std::move(p);
   }
   // The last enumerated candidate has a long first slice and singleton suffix.
   last=dev(x,0,m-k+1);
   if(k>=3&&last<static_cast<unsigned>(threshold))break;
  }
 }
 std::vector<std::vector<int>> out(bestp.size()+1);
 for(int i=0;i<static_cast<int>(out.size());++i){int a=i?bestp[i-1]:0;int b=i<static_cast<int>(bestp.size())?bestp[i]:n;for(int j=a;j<b;++j)out[i].push_back(j);}
 return out;
}
}
