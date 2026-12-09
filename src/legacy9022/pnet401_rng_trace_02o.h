#ifndef LANDISR_LEGACY9022_PNET401_RNG_TRACE_02O_HPP
#define LANDISR_LEGACY9022_PNET401_RNG_TRACE_02O_HPP
// PnET-Succession 4.0.1: source-derived CONSUMPTION order of raw uniform
// variates. This is a deterministic replay adapter, NOT the LANDIS-II RNG.
// Sources: PlugIn.cs DiscreteUniformRandom(), SiteCohorts.cs GetRandomRange()
// and Grow() precipitation assignment. All cohort positions are zero-based.
#include <vector>
#include <string>
#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <limits>
namespace pnet401_legacy9022 {
struct RawDraw401 {
  std::string phase;
  int bin;                // zero based bin for a shuffle, -1 for rain
  int call_index;         // chronological discrete call, 1 based
  int raw_position_first; // chronological raw uniform, 1 based
  int min_inclusive;
  int max_inclusive;
  double unused_u, used_u;
  int result;
};
struct ReplayOrder401 {
  std::vector<int> cohort_order; // zero-based original cohort positions, visitation order
  std::vector<int> bin_order;    // zero-based bin label for each visited cohort
  std::vector<int> rain_draws;   // each 1..number_of_sublayers
  std::vector<int> events_per_sublayer; // in visitation order (not cohort order)
  std::vector<int> events_by_cohort;    // original cohort order
  std::vector<RawDraw401> ledger;
  int first_raw_cursor, next_raw_cursor; // 1-based cursor into entire stream
};
class UniformReplay401 {
  const std::vector<double>& stream_;
  size_t pos_;
 public:
  UniformReplay401(const std::vector<double>& raw, int cursor)
    : stream_(raw),pos_(0) {
    if(cursor<1 || static_cast<size_t>(cursor-1)>raw.size())
      throw std::invalid_argument("02O invalid 1-based raw stream cursor");
    for(double u:raw)
      if(!std::isfinite(u)||u<0.||u>=1.)
        throw std::invalid_argument("02O raw uniforms must be finite in [0,1)");
    pos_=static_cast<size_t>(cursor-1);
  }
  int cursor() const {return static_cast<int>(pos_)+1;}
  int discrete(int a, int b, const std::string& stage, int bin,
               std::vector<RawDraw401>& trace) {
    if(a>b||b==std::numeric_limits<int>::max())
      throw std::invalid_argument("02O invalid discrete bounds");
    if(pos_+2>stream_.size())
      throw std::out_of_range("02O insufficient raw uniforms: C# consumes TWO NextDouble calls");
    const int at=cursor();
    // In the historical C# code the first NextDouble is discarded after
    // changing Alpha/Beta; the SECOND value selects the integer.
    const double unused=stream_[pos_++];
    const double used=stream_[pos_++];
    const double value=static_cast<double>(a)+
                      (static_cast<double>(b)+1.-static_cast<double>(a))*used;
    const int result=std::min(static_cast<int>(value),b);
    trace.push_back({stage,bin,static_cast<int>(trace.size())+1,
                     at,a,b,unused,used,result});
    return result;
  }
};
inline ReplayOrder401 replay_order_precip_401(
     const std::vector<std::vector<int>>& bins, int n_events,
     const std::vector<double>& uniforms, int first_cursor=1) {
  if(bins.empty()||bins.size()>1000000 || n_events<1 || n_events>1000000)
    throw std::invalid_argument("02O expected nonempty bins and positive rain events");
  size_t total=0;
  for(auto &b:bins){
    if(b.empty()) throw std::invalid_argument("02O empty canopy bin");
    total+=b.size();
    if(total>1000000)throw std::invalid_argument("02O too many sublayers");
  }
  std::vector<unsigned char> seen(total,0);
  for(const auto& b:bins)for(int x:b){
    if(x<0||static_cast<size_t>(x)>=total||seen[static_cast<size_t>(x)])
      throw std::invalid_argument("02O bins must partition cohort positions 0..N-1");
    seen[static_cast<size_t>(x)]=1;
  }
  UniformReplay401 rng(uniforms,first_cursor);
  ReplayOrder401 out;out.first_raw_cursor=first_cursor;
  std::vector<std::vector<int>> randomized(bins.size());
  // GetRandomRange() loops bins in ASCENDING order, with a shrinking list.
  for(size_t b=0;b<bins.size();++b){
    std::vector<int> choices=bins[b];
    while(!choices.empty()){
      const int ix=rng.discrete(0,static_cast<int>(choices.size())-1,
                          "GetRandomRange",static_cast<int>(b),out.ledger);
      randomized[b].push_back(choices[static_cast<size_t>(ix)]);
      choices.erase(choices.begin()+ix);
    }
  }
  // SiteCohorts.Grow() consumes the precipitation event assignments
  // AFTER GetRandomRange and BEFORE visiting cohorts top to bottom.
  out.rain_draws.reserve(static_cast<size_t>(n_events));
  out.events_per_sublayer.assign(total,0);
  for(int k=0;k<n_events;++k){
    const int recipient=rng.discrete(1,static_cast<int>(total),
                                    "PrecipEvents",-1,out.ledger);
    out.rain_draws.push_back(recipient);
    ++out.events_per_sublayer[static_cast<size_t>(recipient-1)];
  }
  // Grow visits bins in DESCENDING order, but preserves the randomly chosen
  // order within each bin.
  for(size_t b=bins.size();b>0;--b){
    for(int x:randomized[b-1]){
      out.cohort_order.push_back(x);
      out.bin_order.push_back(static_cast<int>(b-1));
    }
  }
  out.events_by_cohort.assign(total,0);
  for(size_t i=0;i<total;++i)
    out.events_by_cohort[static_cast<size_t>(out.cohort_order[i])]=
      out.events_per_sublayer[i];
  out.next_raw_cursor=rng.cursor();
  return out;
}
} // namespace pnet401_legacy9022
#endif
