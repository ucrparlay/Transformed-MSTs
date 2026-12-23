#ifndef TMST_TWO_THREE_TREE_H_
#define TMST_TWO_THREE_TREE_H_

#include <algorithm>
#include <cassert>
#include <limits>
#include <utility>

#include "tmst/join_tree.h"

namespace tmst::detail {

// A singleton has height 1. Joining two or three trees of equal height
// raises the retained root by one. Its degree can exceed three.
struct TwoThreeRule {
  static constexpr const char* kName = "2-3-tree-";

  // Every height below the root's height appears once or twice, in order.
  template <class Tree>
  static bool CheckChildren(const Tree& t, int x) {
    int expected = t.nodes[x].rank - 1;
    int c = t.nodes[x].first;
    while (c != -1) {
      if (expected < 1 || t.nodes[c].rank != expected) return false;
      c = t.nodes[c].next;
      if (c != -1 && t.nodes[c].rank == expected) c = t.nodes[c].next;
      --expected;
    }
    return expected == 0;
  }

  // Reuse the sibling links to collect an unordered batch.
  template <class Tree>
  static void Collect(Tree& t, int& head, int batch) {
    while (batch != -1) t.Push(head, t.Pop(batch));
  }

  template <class Tree>
  static int Finish(Tree& t, int x, int shortcuts) {
    t.Push(shortcuts, x);
    return shortcuts;
  }

  template <class Tree>
  static int Rebuild(Tree& t, int x, int batch) {
    return t.Repair(x, {.incoming = batch, .low = 1});
  }

  // Retain the root with the lightest parent edge. The new children are
  // taller than all its old children, so both can be prepended.
  template <class Tree>
  static int Join(Tree& t, int a, int b, int c) {
    if (t.nodes[b].wt < t.nodes[a].wt) std::swap(a, b);
    if (c != -1 && t.nodes[c].wt < t.nodes[a].wt) std::swap(a, c);
    for (int child : {b, c}) {
      if (child == -1) continue;
      assert(t.nodes[child].rank == t.nodes[a].rank);
      t.JoinBelow(a, child);
      t.Push(t.nodes[a].first, child);
    }
    ++t.nodes[a].rank;
    return a;
  }

  // Process only the affected heights. Leave one or two children at each
  // occupied height. All children above the first gap must be promoted.
  template <class Tree>
  int Fix(Tree& t, int x, ChildEdits edits) {
    int& height = t.nodes[x].rank;
    int low = std::min(height, edits.low), high = low - 1;
    auto put = [&](int a) {
      int i = t.nodes[a].rank;
      low = std::min(low, i);
      high = std::max(high, i);
      t.Push(buckets[i].head, a);
      ++buckets[i].count;
    };
    while (edits.incoming != -1) put(t.Pop(edits.incoming));
    int& kids = t.nodes[x].first;
    while (kids != -1 && t.nodes[kids].rank >= low) put(t.Pop(kids));

    int above = -1;
    height = low;
    for (int i = low; i <= high; ++i) {
      auto& row = buckets[i];
      while (row.count >= 3) {
        int a = t.Pop(row.head), b = t.Pop(row.head);
        // With exactly three candidates, joining two keeps this height
        // occupied.
        int c = row.count == 3 ? -1 : t.Pop(row.head);
        row.count -= c == -1 ? 2 : 3;
        put(Join(t, a, b, c));
      }
      if (row.count == 0) continue;
      int a = t.Pop(row.head);
      int b = row.count == 2 ? t.Pop(row.head) : -1;
      row.count = 0;
      // For equal heights, promote the lighter edge first. Only it can rotate.
      if (b != -1 && t.nodes[b].wt < t.nodes[a].wt) std::swap(a, b);
      int& list = i == height ? kids : above;
      if (b != -1) t.Push(list, b);
      t.Push(list, a);
      if (i == height) ++height;
    }
    return above;
  }

 private:
  // A tree of height h contains at least 2^(h-1) vertices. One array
  // suffices for the entire forest and every call empties the buckets it uses.
  struct Bucket {
    int head = -1, count = 0;
  };
  Bucket buckets[std::numeric_limits<int>::digits + 1]{};
};

}  // namespace tmst::detail

namespace tmst {

template <LinkMode kLink, class W = int>
using TwoThreeTree = detail::JoinTree<kLink, W, detail::TwoThreeRule>;

}  // namespace tmst

#endif  // TMST_TWO_THREE_TREE_H_
