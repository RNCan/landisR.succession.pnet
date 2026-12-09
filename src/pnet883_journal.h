#pragma once
#include <vector>
#include <string>
#include <set>
#include <stdexcept>
#include <utility>
namespace pnet883 {
// Request order is the order of the producer's actual cohort traversal.
// Biomass callbacks apply all partial (including zero) requests immediately;
// full removals follow in the original enumeration order within each visit.
struct Request {int visit,cell,age,above,requested;std::string species;bool age_only;};
inline std::vector<int> allocation_order(const std::vector<Request>& a) {
  std::vector<int> out,kills;out.reserve(a.size());
  int visit=0,cell=0;bool age_only=false;std::set<std::pair<std::string,int>> seen;
  auto fail=[](const char* msg){throw std::invalid_argument(msg);};
  for(int i=0;i<static_cast<int>(a.size());++i){const auto& x=a[i];
    if(x.visit<1||x.visit<visit||x.cell<1||x.age<1||x.species.empty()||x.above<=0||x.requested<0||x.requested>x.above)fail("invalid native request");
    if(x.visit!=visit){out.insert(out.end(),kills.begin(),kills.end());kills.clear();seen.clear();visit=x.visit;cell=x.cell;age_only=x.age_only;}
    if(x.cell!=cell||x.age_only!=age_only||!seen.emplace(x.species,x.age).second)fail("inconsistent visit or duplicate cohort request");
    if(x.requested==x.above)kills.push_back(i);
    else if(x.age_only){if(x.requested!=0)fail("age-only visit contains partial removal");}
    else out.push_back(i);
  }
  out.insert(out.end(),kills.begin(),kills.end());return out;
}
}
