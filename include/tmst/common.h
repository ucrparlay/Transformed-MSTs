#ifndef TMST_COMMON_H_
#define TMST_COMMON_H_

#include <algorithm>
#include <concepts>
#include <cstdint>
#include <limits>
#include <optional>
#include <ranges>
#include <string>
#include <utility>
#include <vector>

namespace tmst {

enum class LinkMode { Perch, Stitch1Side, Stitch2Side };

constexpr const char* ToString(LinkMode mode) {
  switch (mode) {
    case LinkMode::Perch:
      return "perch";
    case LinkMode::Stitch1Side:
      return "stitch-single";
    case LinkMode::Stitch2Side:
      return "stitch-double";
  }
  return "?";
}

// The interface of every structure; PathMax returns nullopt if u == v or
// u and v are disconnected.
template <class T>
concept IncrementalMST =
    std::constructible_from<T, int> &&
    requires(T t, const T ct, int u, int v, typename T::weight_type w) {
      { t.Insert(u, v, w) } -> std::same_as<void>;
      {
        t.PathMax(u, v)
      } -> std::same_as<std::optional<typename T::weight_type>>;
      { ct.Check() } -> std::same_as<bool>;
      { T::Name() } -> std::convertible_to<std::string>;
    };

// Walks from u and v up to their LCA.
template <class W>
std::optional<W> PathMaxWalk(const std::vector<int>& p,
                             const std::vector<W>& wt, int u, int v) {
  if (u == v) return std::nullopt;
  int du = 0, dv = 0, ru = u, rv = v;
  while (p[ru] != -1) ru = p[ru], du++;
  while (p[rv] != -1) rv = p[rv], dv++;
  if (ru != rv) return std::nullopt;
  W res = std::numeric_limits<W>::lowest();
  for (; du > dv; du--) res = std::max(res, wt[u]), u = p[u];
  for (; dv > du; dv--) res = std::max(res, wt[v]), v = p[v];
  while (u != v) {
    res = std::max(res, std::max(wt[u], wt[v]));
    u = p[u];
    v = p[v];
  }
  return res;
}

template <class W>
struct PathMeeting {
  int vertex;
  W weight;
};

// With ranks strictly increasing toward the root, the endpoint whose parent
// has the lower rank cannot be a proper ancestor of the other endpoint.
template <bool kCollectWeight, class Weights, class Promote>
auto WalkByParentRank(const auto& p, const Weights& wt, const auto& rank,
                      int u, int v, Promote promote)
    -> PathMeeting<std::ranges::range_value_t<Weights>> {
  using W = std::ranges::range_value_t<Weights>;
  W weight = std::numeric_limits<W>::lowest();
  if constexpr (std::numeric_limits<W>::has_infinity) {
    weight = -std::numeric_limits<W>::infinity();
  }
  int pu = p[u], pv = p[v];
  while (u != v) {
    if (pu == -1 || (pv != -1 && rank[pv] < rank[pu])) {
      std::swap(u, v);
      std::swap(pu, pv);
    }
    if (pu == -1) return {-1, weight};  // Both sides reached distinct roots.

    if (promote(u, pu)) {
      // A promotion preserves the bottleneck and may change the other parent.
      pv = p[v];
    } else {
      if constexpr (kCollectWeight) weight = std::max(weight, wt[u]);
      u = pu;
    }
    pu = p[u];
  }
  return {u, weight};
}

template <class Weights>
auto PathMaxByParentRank(const auto& p, const Weights& wt, const auto& rank,
                         int u, int v)
    -> std::optional<std::ranges::range_value_t<Weights>> {
  if (u == v) return std::nullopt;
  const auto meeting = WalkByParentRank<true>(
      p, wt, rank, u, v, [](int, int) { return false; });
  if (meeting.vertex == -1) return std::nullopt;
  return meeting.weight;
}

// Checks that p is a forest whose roots are exactly the vertices of weight
// max(), and that s (if given) holds the subtree sizes.
template <class Weights>
bool CheckForest(const auto& p, const Weights& wt,
                 const std::vector<int>* s = nullptr,
                 std::vector<int>* depth = nullptr) {
  using W = std::ranges::range_value_t<Weights>;
  const int n = static_cast<int>(p.size());
  if (static_cast<int>(wt.size()) != n) return false;
  if (s != nullptr && static_cast<int>(s->size()) != n) return false;
  for (int v = 0; v < n; v++) {
    if (p[v] < -1 || p[v] >= n) return false;
    if ((p[v] == -1) != (wt[v] == std::numeric_limits<W>::max())) {
      return false;
    }
  }

  // state: 0 = new, 1 = on the stack, 2 = done
  std::vector<int> d(n, 0);
  std::vector<uint8_t> state(n, 0);
  std::vector<int> stack;
  for (int v = 0; v < n; v++) {
    int x = v;
    while (state[x] == 0) {
      state[x] = 1;
      stack.push_back(x);
      if (p[x] == -1) break;
      x = p[x];
    }
    int dx;
    if (state[x] == 1 && p[x] == -1) {  // reached a new root
      stack.pop_back();
      state[x] = 2;
      d[x] = dx = 0;
    } else if (state[x] == 1) {
      return false;  // cycle
    } else {
      dx = d[x];
    }
    while (!stack.empty()) {
      int y = stack.back();
      stack.pop_back();
      state[y] = 2;
      d[y] = ++dx;
    }
  }

  if (s != nullptr) {
    int max_d = 0;
    for (int v = 0; v < n; v++) max_d = std::max(max_d, d[v]);
    std::vector<int> start(max_d + 2, 0), order(n);
    for (int v = 0; v < n; v++) start[d[v] + 1]++;
    for (int i = 1; i <= max_d + 1; i++) start[i] += start[i - 1];
    for (int v = 0; v < n; v++) order[start[d[v]]++] = v;
    std::vector<int64_t> size(n, 1);
    for (int i = n - 1; i >= 0; i--) {
      int v = order[i];
      if (p[v] != -1) size[p[v]] += size[v];
    }
    for (int v = 0; v < n; v++) {
      if (size[v] != (*s)[v]) return false;
    }
  }
  if (depth != nullptr) *depth = std::move(d);
  return true;
}

}  // namespace tmst

#endif  // TMST_COMMON_H_
