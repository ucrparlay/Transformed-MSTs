#ifndef TMST_AM_TREE_LAZY_H_
#define TMST_AM_TREE_LAZY_H_

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "tmst/common.h"

namespace tmst {

// Both stitch modes calibrate up to the meeting point.
template <LinkMode kLink, class W = int>
class LazyAMTree {
 public:
  using weight_type = W;

  explicit LazyAMTree(int n) : p(n, -1), wt(n, kInf), s(n, 1) {}

  static std::string Name() {
    return std::string("am-lazy-") + ToString(kLink);
  }

  void Insert(int u, int v, W w) {
    assert(w < kInf);
    if (u == v) return;
    if constexpr (kLink == LinkMode::Perch) {
      UpwardCalibrate(u);
      UpwardCalibrate(v);
      PerchLink(u, v, w);
    } else {
      const int lca = CalibratePair<false>(u, v).vertex;
      if constexpr (kLink == LinkMode::Stitch1Side) {
        StitchOneSided(u, v, w);
      } else {
        StitchTwoSided(u, v, w, lca);
      }
    }
  }

  std::optional<W> PathMax(int u, int v) {
    if (u == v) return std::nullopt;
    if constexpr (kLink == LinkMode::Perch) {
      UpwardCalibrate(u);
      UpwardCalibrate(v);
      return PathMaxByParentRank(p, wt, s, u, v);
    } else {
      const auto meeting = CalibratePair<true>(u, v);
      if (meeting.vertex == -1) return std::nullopt;
      return meeting.weight;
    }
  }

  bool Check() const { return CheckForest(p, wt, &s); }

 private:
  static constexpr W kInf = std::numeric_limits<W>::max();

  // s(x) > 2/3 s(y)
  bool IsHeavy(int x, int y) const {
    return 3 * static_cast<int64_t>(s[x]) > 2 * static_cast<int64_t>(s[y]);
  }

  void Promote(int x) {
    int y = p[x];
    s[y] -= s[x];
    if (p[y] != -1 && wt[x] >= wt[y]) {  // shortcut
      p[x] = p[y];
    } else {  // rotate
      s[x] += s[y];
      std::swap(wt[x], wt[y]);
      p[x] = p[y];
      p[y] = x;
    }
  }

  void UpwardCalibrate(int x) {
    while (p[x] != -1) {
      int y = p[x];
      if (IsHeavy(x, y)) {
        Promote(x);
      } else {
        x = y;
      }
    }
  }

  template <bool kCollectWeight>
  auto CalibratePair(int u, int v) {
    return WalkByParentRank<kCollectWeight>(
        p, wt, s, u, v, [this](int x, int parent) {
          if (!IsHeavy(x, parent)) return false;
          Promote(x);
          return true;
        });
  }

  // Promotes x until it is a root or a child of stop.
  void Perch(int x, int stop) {
    while (p[x] != -1 && p[x] != stop) Promote(x);
  }

  void PerchLink(int u, int v, W w) {
    Perch(v, -1);
    Perch(u, v);
    if (p[u] == v) {
      if (w < wt[u]) wt[u] = w;
    } else {
      if (s[u] > s[v]) std::swap(u, v);
      p[u] = v;
      wt[u] = w;
      s[v] += s[u];
    }
  }

  struct StitchFront {
    int vertex;
    int old_size;
    int64_t size_delta = 0;
  };

  // Finalize the current vertex and carry its size change to the old parent.
  // When linking, the old parent instead loses the whole original subtree.
  void AdvanceStitch(StitchFront& from, StitchFront& to, W& w, bool link) {
    const int x = from.vertex;
    const int parent = p[x];
    const int size = static_cast<int>(from.old_size + from.size_delta);
    if (from.size_delta != 0) s[x] = size;
    if (link) {
      to.size_delta += size;
      from.size_delta = -from.old_size;
      p[x] = to.vertex;
      std::swap(w, wt[x]);
    }
    from.vertex = parent;
    if (parent != -1) from.old_size = s[parent];
  }

  void FinishStitchSizes(const StitchFront& a, const StitchFront& b) {
    if (a.vertex == b.vertex) {
      // At the LCA, every vertex lost on one path was gained on the other.
      assert(a.size_delta + b.size_delta == 0);
      return;
    }

    // Linking two components adds a subtree to the remaining ancestor path.
    const auto& remaining = a.vertex == -1 ? b : a;
    if (remaining.size_delta == 0) return;
    for (int x = remaining.vertex; x != -1; x = p[x]) {
      s[x] = static_cast<int>(s[x] + remaining.size_delta);
    }
  }

  void StitchOneSided(int u, int v, W w) {
    StitchFront a{u, s[u]}, b{v, s[v]};
    while (a.vertex != b.vertex && a.vertex != -1) {
      if (b.old_size < a.old_size) std::swap(a, b);
      AdvanceStitch(a, b, w, w < wt[a.vertex]);
    }
    FinishStitchSizes(a, b);
  }

  // The original paths are disjoint below their LCA. Each front finalizes
  // vertices as it leaves them, even when advancing without linking.
  void StitchTwoSided(int u, int v, W w, int lca) {
    StitchFront a{u, s[u]}, b{v, s[v]};
    while (a.vertex != b.vertex && a.vertex != -1) {
      // Treat the LCA as the root of the affected subtree.
      if (a.vertex != lca && w >= wt[a.vertex]) {
        AdvanceStitch(a, b, w, false);
      } else if (b.vertex != lca && w >= wt[b.vertex]) {
        AdvanceStitch(b, a, w, false);
      } else {
        if (b.old_size < a.old_size ||
            (b.old_size == a.old_size && b.vertex < a.vertex)) {
          std::swap(a, b);
        }
        AdvanceStitch(a, b, w, true);
      }
    }
    FinishStitchSizes(a, b);
  }

  std::vector<int> p;  // parent, -1 for a root
  std::vector<W> wt;   // parent edge weight, max() for a root
  std::vector<int> s;  // subtree size
};

}  // namespace tmst

#endif  // TMST_AM_TREE_LAZY_H_
