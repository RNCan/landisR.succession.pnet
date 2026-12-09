#pragma once
#include "pnet79_session.h"
namespace pnet107 {
template<class Sink> void visit_grid(const pnet79::Session& s,Sink&& sink) {
 s.valid();
 for(const auto& p:s.engine.x.plan){auto q=pnet69::coord(p.site);sink(q.first,q.second,p.eco);}
}
}
