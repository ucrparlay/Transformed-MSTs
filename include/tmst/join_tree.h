#ifndef TMST_JOIN_TREE_H_
#define TMST_JOIN_TREE_H_

#include <algorithm>
#include <cassert>
#include <limits>
#include <optional>
#include <ranges>
#include <string>
#include <utility>
#include <vector>

#include "tmst/common.h"

namespace tmst::detail {

// The experiment runner substitutes its version tracker at compile time.
struct NoTracking {
  explicit NoTracking(int) {}
  void NextOp() {}
  void Touch(int) {}
  void Promotion(bool, bool) {}
  void JoinBelow() {}
  void StitchStep(bool, bool) {}
  void PerchAttach() {}
};

// Pending child-list edits at one vertex. At the LCA two children can leave.
// Their minimum old rank locates the scan, and their total size is needed by
// AM-tree Pro. Incoming roots are already balanced.
struct ChildEdits {
  int incoming = -1;
  int low = std::numeric_limits<int>::max();
  int removed = 0;

  void Remove(int old_rank) {
    low = std::min(low, old_rank);
    removed += old_rank;
  }
};

// Stitch reads the rank and parent, then often edits the same vertex's
// weight and sibling links. Keep those fields in one record per vertex.
template <class W>
struct JoinNode {
  int p = -1;
  W wt = std::numeric_limits<W>::max();
  int rank = 1;
  int first = -1, next = -1;
  bool operator==(const JoinNode&) const = default;
};

// Both trees keep children in descending order of rank (height or size).
// The rule determines which siblings to join and which children to promote.
template <LinkMode kLink, class W, class Rule, class Tracker = NoTracking>
class JoinTree {
 public:
  using weight_type = W;

  explicit JoinTree(int n) : nodes(n), vt(n) {}

  static std::string Name() {
    return std::string(Rule::kName) + ToString(kLink);
  }

  void Insert(int u, int v, W w) {
    assert(w < kInf);
    vt.NextOp();
    if (u == v) return;
    if constexpr (kLink == LinkMode::Perch) {
      PerchLink(u, v, w);
    } else {
      StitchLink(u, v, w);
    }
  }

  std::optional<W> PathMax(int u, int v) const {
    return ReadOnlyQuery(u, v, [] {});
  }

  // Mutating alternative for current-version queries only. Repairs can
  // move a shortcut's source again, so the walk follows the original paths.
  std::optional<W> PathMaxShortcut(int u, int v) {
    return ShortcutQuery(u, v, [](int) {});
  }

  bool Check() const {
    const auto p = std::views::transform(nodes, &JoinNode<W>::p);
    const auto wt = std::views::transform(nodes, &JoinNode<W>::wt);
    if (!CheckForest(p, wt)) return false;
    const int n = static_cast<int>(nodes.size());
    std::vector<bool> listed(n);
    for (int x = 0; x < n; ++x) {
      if (nodes[x].rank < 1 || nodes[x].rank > n) return false;
      for (int c = nodes[x].first; c != -1; c = nodes[c].next) {
        if (c < 0 || c >= n || listed[c] || nodes[c].p != x) return false;
        listed[c] = true;
      }
      if (!Rule::CheckChildren(*this, x)) return false;
    }
    for (int x = 0; x < n; ++x) {
      if (listed[x] != (nodes[x].p != -1)) return false;
      if (nodes[x].p == -1 && nodes[x].next != -1) return false;
    }
    return true;
  }

 protected:
  // Used by the instrumented types when collecting forest statistics.
  std::vector<JoinNode<W>> nodes;
  [[no_unique_address]] Tracker vt;

 private:
  friend Rule;
  static constexpr W kInf = std::numeric_limits<W>::max();
  [[no_unique_address]] Rule rule;

  void Push(int& head, int x) {
    nodes[x].next = head;
    head = x;
  }

  int Pop(int& head) {
    int x = head;
    head = nodes[x].next;
    nodes[x].next = -1;
    return x;
  }

  // A subtree being repaired can reuse its next pointer. Splice it out
  // using the original parent and successor, independent of the new tree.
  void Unlist(int parent, int x, int successor) {
    int* link = &nodes[parent].first;
    while (*link != x) {
      assert(*link != -1);
      link = &nodes[*link].next;
    }
    *link = successor;
  }

  void Detach(int x) {
    if (nodes[x].p != -1)
      Unlist(nodes[x].p, x, std::exchange(nodes[x].next, -1));
  }

  // The caller manages child lists. A rotation changes both parent edges,
  // while a shortcut changes only the promoted child's edge.
  bool Promote(int x) {
    int y = nodes[x].p, z = nodes[y].p;
    nodes[x].p = z;
    vt.Touch(x);
    const bool rotate = z == -1 || nodes[x].wt < nodes[y].wt;
    vt.Promotion(rotate, z == -1);
    if (!rotate) return false;
    nodes[y].p = x;
    std::swap(nodes[x].wt, nodes[y].wt);
    vt.Touch(y);
    return true;
  }

  // Slide xb onto the lighter sibling edge xa, retaining b's edge weight.
  void JoinBelow(int a, int b) {
    assert(nodes[a].p == nodes[b].p && nodes[a].wt <= nodes[b].wt);
    nodes[b].p = a;
    vt.JoinBelow();
    vt.Touch(b);
  }

  // Fix returns the children to promote over x, largest first. The next
  // pointer of each rotated root saves the shortcuts preceding that rotation.
  // On the way back up, the rotated roots need only sibling joins.
  int Repair(int x, ChildEdits edits) {
    int stop = nodes[x].p, saved = -1;
    int above = rule.Fix(*this, x, edits);
    while (above != -1) {
      int a = Pop(above);
      Push(saved, a);
      if (Promote(a)) saved = -1;
    }
    for (;;) {
      int batch = Rule::Finish(*this, x, saved);
      int y = nodes[x].p;
      if (y == stop) return batch;
      saved = std::exchange(nodes[y].next, -1);
      [[maybe_unused]] int more = rule.Fix(*this, y, {.incoming = batch});
      assert(more == -1);
      x = y;
    }
  }

  // Keep x outside the lists until it reaches the root or the stop vertex.
  // Each crossed vertex loses its original path child. Its repair output
  // goes to x on a rotation, or to the next ancestor on a shortcut.
  void Expose(int x, int stop) {
    ChildEdits edits;
    edits.Remove(nodes[x].rank);
    Detach(x);
    while (nodes[x].p != -1 && nodes[x].p != stop) {
      int y = nodes[x].p, old = nodes[y].rank;
      Detach(y);
      bool rotated = Promote(x);
      int batch = Repair(y, edits);
      edits = {};
      edits.Remove(old);
      if (rotated) {
        Rule::Collect(*this, nodes[x].first, batch);
      } else {
        edits.incoming = batch;
      }
    }
    if (edits.incoming != -1) {
      assert(stop != -1 && nodes[x].p == stop);
      Rule::Collect(*this, nodes[stop].first, edits.incoming);
    }
  }

  void PerchLink(int u, int v, W w) {
    Expose(u, -1);
    Expose(v, u);
    // The endpoints are either two roots or adjacent with v below u.
    if (w < nodes[v].wt) {
      nodes[v].p = u;
      nodes[v].wt = w;
      vt.PerchAttach();
      vt.Touch(v);
    }
    int batch = Rule::Rebuild(*this, v, -1);
    [[maybe_unused]] int root = Rule::Rebuild(*this, u, batch);
    assert(nodes[root].p == -1 && nodes[root].next == -1);
  }

  // If u is an ancestor of v, rank(u) >= rank(parent(v)). Check both
  // directions before advancing either cursor. The two climbs can overlap
  // whenever neither endpoint can be the LCA.
  template <class Visit>
  std::optional<W> ReadOnlyQuery(int u, int v, Visit visit) const {
    if (u == v) return std::nullopt;
    W answer = std::numeric_limits<W>::lowest();
    if constexpr (std::numeric_limits<W>::has_infinity)
      answer = -std::numeric_limits<W>::infinity();
    while (u != v) {
      const int pu = nodes[u].p, pv = nodes[v].p;
      if (pu == -1 && pv == -1) return std::nullopt;
      const bool up_u =
          pv == -1 || (pu != -1 && nodes[u].rank < nodes[pv].rank);
      const bool up_v =
          pu == -1 || (pv != -1 && nodes[v].rank < nodes[pu].rank);
      if (up_u) {
        visit();
        answer = std::max(answer, nodes[u].wt);
        u = pu;
      }
      if (up_v) {
        visit();
        answer = std::max(answer, nodes[v].wt);
        v = pv;
      }
    }
    return answer;
  }

  // Each arm has at most one bypass in flight. Deliver the repaired
  // subtree at the first ancestor with a strictly heavier outgoing edge.
  // Until that ancestor is reached, repair the old path bottom-up.
  template <class Visit>
  std::optional<W> ShortcutQuery(int u, int v, Visit visit) {
    if (u == v) return std::nullopt;
    vt.NextOp();
    struct Bypass {
      int target = -1, roots = -1;
      void Deliver(JoinTree& t, int x, ChildEdits& edits) {
        if (target != x) return;
        Rule::Collect(t, edits.incoming, roots);
        target = roots = -1;
      }
    };
    struct Arm {
      int x;
      ChildEdits edits{};
      Bypass pending{};
    };
    // Return the child-list edits for the old parent. Ancestors still
    // have their old ranks, weights and parents when we first visit them.
    auto update = [&](int x, ChildEdits edits, Bypass* bypass) {
      ChildEdits up;
      const bool changed = edits.removed || edits.incoming != -1;
      if (!bypass && !changed) return up;
      int y = nodes[x].p, old_rank = nodes[x].rank,
          successor = std::exchange(nodes[x].next, -1);
      if (bypass) {
        nodes[x].p = bypass->target;
        vt.Touch(x);
      }
      int batch = changed ? Repair(x, edits) : x;
      if (y == -1) {
        assert(!bypass && nodes[batch].p == -1 && nodes[batch].next == -1);
      } else if (!bypass && batch == x && nodes[x].next == -1 &&
                 nodes[x].rank == old_rank) {
        nodes[x].next = successor;
      } else {
        Unlist(y, x, successor);
        up.Remove(old_rank);
        if (bypass) bypass->roots = batch;
        else up.incoming = batch;
      }
      return up;
    };
    auto finish = [&](int x, ChildEdits edits, Bypass a, Bypass b) {
      // An arm's shortcut can cross the original LCA. Both deliveries
      // and any resulting rank changes must reach their destinations.
      while (x != -1 && (edits.removed || edits.incoming != -1 ||
                         a.target != -1 || b.target != -1)) {
        a.Deliver(*this, x, edits);
        b.Deliver(*this, x, edits);
        int y = nodes[x].p;
        edits = update(x, edits, nullptr);
        x = y;
      }
      assert(a.target == -1 && b.target == -1);
    };

    W answer = std::numeric_limits<W>::lowest();
    if constexpr (std::numeric_limits<W>::has_infinity)
      answer = -std::numeric_limits<W>::infinity();
    Arm a{u}, b{v};
    while (a.x != b.x) {
      int y = nodes[a.x].p, z = nodes[b.x].p;
      if (y == -1 || (z != -1 && nodes[z].rank < nodes[y].rank)) {
        std::swap(a, b);
        std::swap(y, z);
      }
      if (y == -1) {
        finish(a.x, a.edits, a.pending, {});
        finish(b.x, b.edits, b.pending, {});
        return std::nullopt;
      }
      int x = a.x;
      answer = std::max(answer, nodes[x].wt);
      a.pending.Deliver(*this, x, a.edits);
      int skipped = 0;
      if (a.pending.target == -1 && nodes[x].wt >= nodes[y].wt) {
        int dest = y;
        do {
          ++skipped;
          dest = nodes[dest].p;
        } while (nodes[x].wt >= nodes[dest].wt);
        a.pending.target = dest;
      }
      visit(skipped);
      a.edits = update(x, a.edits, skipped ? &a.pending : nullptr);
      a.x = y;
    }
    a.edits.low = std::min(a.edits.low, b.edits.low);
    a.edits.removed += b.edits.removed;
    Rule::Collect(*this, a.edits.incoming, b.edits.incoming);
    finish(a.x, a.edits, a.pending, b.pending);
    return answer;
  }

  // A cursor carries all edits at an unprocessed vertex. Its rank is still
  // the pre-insertion rank, so both old paths can be merged in one pass.
  void StitchLink(int u, int v, W w) {
    struct Cursor {
      int x = -1;
      ChildEdits edits{};
      // Merge old path children with the new attachments only once. In
      // particular, a two-sided climb can deliver a large path child early.
      int attachments = -1;
    };
    auto key = [&](int x) { return std::pair{nodes[x].rank, x}; };
    Cursor a{u}, b{v};
    while (a.x != -1) {
      if (b.x != -1) {
        if (key(b.x) < key(a.x)) std::swap(a, b);
        if constexpr (kLink == LinkMode::Stitch2Side) {
          // Let the higher cursor climb only if the lower one cannot, and
          // its next key is already higher. This excludes ancestors of the
          // other cursor and limits the number of receivers across a rank.
          if (w < nodes[a.x].wt && w >= nodes[b.x].wt &&
              (nodes[a.x].p == -1 || key(nodes[a.x].p) > key(b.x)))
            std::swap(a, b);
        }
      }
      if constexpr (kLink == LinkMode::Stitch2Side) {
        if (a.attachments != -1)
          Rule::Collect(*this, a.edits.incoming, a.attachments);
      }
      int x = a.x, q = nodes[x].p;
      // If the paths meet, both sets of edits belong to the same cursor.
      Cursor parent{q};
      Cursor& up = q == b.x ? b : parent;
      bool attach = b.x != -1 && w < nodes[x].wt;
      if (b.x != -1) vt.StitchStep(attach, q == -1);
      bool changed = a.edits.removed || a.edits.incoming != -1;
      if (attach || changed) {
        const int old_rank = nodes[x].rank;
        // The old parent is not processed until this subtree is complete.
        // Reserve x's old slot until we know whether we can keep it.
        const int old_next = std::exchange(nodes[x].next, -1);
        if (attach) {
          nodes[x].p = b.x;
          std::swap(w, nodes[x].wt);
          vt.Touch(x);
        }
        int batch = changed ? Repair(x, a.edits) : x;
        if ((!attach || b.x == q) && batch == x && nodes[x].next == -1 &&
            nodes[x].rank == old_rank) {
          nodes[x].next = old_next;
        } else {
          if (q != -1) {
            up.edits.Remove(old_rank);
            Unlist(q, x, old_next);
          }
          if (attach) {
            if constexpr (kLink == LinkMode::Stitch2Side)
              Rule::Collect(*this, b.attachments, batch);
            else Rule::Collect(*this, b.edits.incoming, batch);
          } else if (q != -1) {
            Rule::Collect(*this, up.edits.incoming, batch);
          }
        }
      } else if (b.x == -1) {
        return;  // No edits remain on the common suffix.
      }
      // A light edge with no edits needs only a climb. After meeting or
      // exhausting one path, finish the other without a pending edge.
      if (q == -1 || q == b.x) {
        a = std::exchange(b, {});
      } else {
        a = parent;
      }
    }
  }
};

}  // namespace tmst::detail

#endif  // TMST_JOIN_TREE_H_
