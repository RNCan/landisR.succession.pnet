#pragma once
#include "pnet81_projection.h"
namespace pnet85 {
struct SpeciesRow {std::string species; int longevity,maturity,effective,max;};
inline std::vector<SpeciesRow> species(const pnet79::Session& s){
 s.valid(); const auto& x=s.engine.x; std::vector<SpeciesRow> out;
 pnet72::ck(x.ward.size()==x.d.species_order.size(),"species catalog coverage");
 for(size_t i=0;i<x.ward.size();++i){const auto& w=x.ward[i];pnet72::ck(w.name==x.d.species_order[i],"species order");float l=pnet72::F(x.d.species.at(w.name),"Longevity");pnet72::ck(std::isfinite(l)&&l>0&&l<=65535&&l==std::floor(l),"invalid longevity");out.push_back({w.name,int(l),w.maturity,w.eff,w.max});}
 return out;
}
}
