#ifndef TMST_OEC_FOREST_H_
#define TMST_OEC_FOREST_H_

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <limits>
#include <numeric>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "tmst/common.h"

namespace tmst {

// A heap-ordered forest with random vertex priorities. Stitch1Side is the
// OEC-forest [Song et al., SIGMOD'24]; Stitch2Side is priority-based stitch.
template <class W = int, LinkMode kLink = LinkMode::Stitch1Side>
class OECForest {
  static_assert(kLink == LinkMode::Stitch1Side || kLink == LinkMode::Stitch2Side,
                "OECForest supports Stitch1Side and Stitch2Side");

 public:
  using weight_type = W;

  explicit OECForest(int n, uint64_t seed = 0)
      : p(n, -1), wt(n, kInf), priority(n) {
    std::mt19937_64 rng(seed);
    std::iota(priority.begin(), priority.end(), 0);
    std::shuffle(priority.begin(), priority.end(), rng);
  }

  static std::string Name() {
    return kLink == LinkMode::Stitch1Side ? "oec-forest"
                                         : "oec-forest-stitch-double";
  }

  void Insert(int u, int v, W w) {
    assert(w < kInf);
    if constexpr (kLink == LinkMode::Stitch1Side) {
      // Each step leaves only endpoints above v in priority. Writing v now
      // cannot affect the parent edges read by the remaining steps.
      while (v != -1 && u != v) {
        if (priority[u] < priority[v]) std::swap(u, v);
        int parent = p[v];
        if (w < wt[v]) {
          p[v] = u;
          std::swap(w, wt[v]);
        }
        v = parent;
      }
    } else {
      // Either endpoint can climb past a parent edge no heavier than w.
      while (u != v && u != -1 && v != -1) {
        if (wt[u] <= w) {
          u = p[u];
        } else if (wt[v] <= w) {
          v = p[v];
        } else {
          if (priority[u] < priority[v]) std::swap(u, v);
          int parent = p[v];
          p[v] = u;
          std::swap(w, wt[v]);
          v = parent;
        }
      }
    }
  }

  std::optional<W> PathMax(int u, int v) const {
    return PathMaxByParentRank(p, wt, priority, u, v);
  }

  bool Check() const {
    if (!CheckForest(p, wt)) return false;
    for (int v = 0; v < static_cast<int>(p.size()); v++) {
      if (p[v] != -1 && priority[p[v]] <= priority[v]) return false;
    }
    return true;
  }

 private:
  static constexpr W kInf = std::numeric_limits<W>::max();

  std::vector<int> p;         // parent, -1 for a root
  std::vector<W> wt;          // parent edge weight, max() for a root
  std::vector<int> priority;  // permutation of 0, ..., n - 1
};

}  // namespace tmst

#endif  // TMST_OEC_FOREST_H_
