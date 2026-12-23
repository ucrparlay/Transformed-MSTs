#ifndef TMST_AM_TREE_PRO_H_
#define TMST_AM_TREE_PRO_H_

#include <algorithm>
#include <cassert>
#include <utility>

#include "tmst/join_tree.h"

namespace tmst::detail {

// Join two trees whose sizes differ by at most a factor of two. In decreasing
// size order, each child has between 1/3 and 2/3 of the remaining vertices.
struct AMProRule {
  static constexpr const char* kName = "am-pro-";

  template <class Tree>
  static bool CheckChildren(const Tree& t, int x) {
    int remaining = t.nodes[x].rank, prev = remaining;
    for (int c = t.nodes[x].first; c != -1; c = t.nodes[c].next) {
      int size = t.nodes[c].rank;
      if (size > prev || 3LL * size < remaining || 3LL * size > 2LL * remaining)
        return false;
      remaining -= size;
      prev = size;
    }
    return remaining == 1;
  }

  // Merge two descending lists, linking the unvisited tail in constant time.
  template <class Tree>
  static void Collect(Tree& t, int& head, int batch) {
    int a = head, b = batch;
    int* tail = &head;
    while (a != -1 && b != -1) {
      *tail = t.Pop(t.nodes[a].rank >= t.nodes[b].rank ? a : b);
      tail = &t.nodes[*tail].next;
    }
    *tail = a != -1 ? a : b;
  }

  // Shortcuts arrive largest first and are stacked in reverse order. The
  // final subtree may have grown, so insert it into the restored order.
  template <class Tree>
  static int Finish(Tree& t, int x, int shortcuts) {
    int batch = -1;
    while (shortcuts != -1) t.Push(batch, t.Pop(shortcuts));
    Collect(t, batch, x);
    return batch;
  }

  // Only Perch's exposed endpoints need their entire size recomputed.
  template <class Tree>
  static int Rebuild(Tree& t, int x, int batch) {
    int kids = std::exchange(t.nodes[x].first, -1);
    Collect(t, kids, batch);
    t.nodes[x].rank = 1;
    return t.Repair(x, {.incoming = kids});
  }

  template <class Tree>
  static int Join(Tree& t, int a, int b) {
    if (t.nodes[b].wt < t.nodes[a].wt) std::swap(a, b);
    assert(t.nodes[a].rank <= 2LL * t.nodes[b].rank &&
           t.nodes[b].rank <= 2LL * t.nodes[a].rank);
    t.JoinBelow(a, b);
    // At most one old child can exceed half the winner's old size.
    int* pos = &t.nodes[a].first;
    if (*pos != -1 && t.nodes[*pos].rank > t.nodes[b].rank)
      pos = &t.nodes[*pos].next;
    t.Push(*pos, b);
    t.nodes[a].rank += t.nodes[b].rank;
    return a;
  }

  template <class Tree>
  static int Fix(Tree& t, int x, ChildEdits edits) {
    int& kids = t.nodes[x].first;
    int& size = t.nodes[x].rank;
    size -= edits.removed;

    // Deleting only largest children leaves a valid suffix. One new
    // largest child can be prepended if it joins directly with that suffix.
    // Leave ties to the merge below to preserve the sibling order.
    if (kids == -1 || edits.low >= t.nodes[kids].rank) {
      int a = edits.incoming;
      if (a == -1) return -1;
      int r = t.nodes[a].rank;
      if (t.nodes[a].next == -1 && (kids == -1 || r > t.nodes[kids].rank) &&
          2LL * r >= size && r <= 2LL * size) {
        t.Push(kids, a);
        size += r;
        return -1;
      }
    }

    int low = edits.low;
    for (int a = edits.incoming; a != -1; a = t.nodes[a].next)
      low = std::min(low, t.nodes[a].rank);

    // Reverse only the changed range and one smaller predecessor. The
    // untouched smaller children and x itself contribute the initial size.
    int todo = -1;
    while (kids != -1) {
      int a = t.Pop(kids);
      while (edits.incoming != -1 &&
             t.nodes[edits.incoming].rank > t.nodes[a].rank)
        t.Push(todo, t.Pop(edits.incoming));
      size -= t.nodes[a].rank;
      t.Push(todo, a);
      if (t.nodes[a].rank < low) break;
    }
    while (edits.incoming != -1) t.Push(todo, t.Pop(edits.incoming));
    assert(size >= 1);

    int above = -1, keep = 0;
    while (todo != -1) {
      int a = t.Pop(todo);
      assert(2LL * t.nodes[a].rank >= size);
      // If accepting a would make the next child too small, join the pair
      // and reinsert the result among the remaining candidates.
      if (todo != -1 && 2LL * t.nodes[todo].rank < size + t.nodes[a].rank) {
        int c = Join(t, a, t.Pop(todo));
        assert(t.nodes[c].rank < 2LL * size);
        int* pos = &todo;
        while (*pos != -1 && t.nodes[*pos].rank < t.nodes[c].rank)
          pos = &t.nodes[*pos].next;
        t.Push(*pos, c);
        continue;
      }
      // From the first oversized child on, promote the entire suffix.
      if (!keep && t.nodes[a].rank > 2LL * size) keep = size;
      t.Push(keep ? above : kids, a);
      size += t.nodes[a].rank;
    }
    if (keep) size = keep;
    return above;
  }
};

}  // namespace tmst::detail

namespace tmst {

template <LinkMode kLink, class W = int>
using AMTreePro = detail::JoinTree<kLink, W, detail::AMProRule>;

}  // namespace tmst

#endif  // TMST_AM_TREE_PRO_H_
