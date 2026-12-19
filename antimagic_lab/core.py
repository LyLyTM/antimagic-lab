"""Antimagic labelings of graphs and digraphs: exact small-scale oracle.

An antimagic labeling of a graph with m edges is a bijection from the edge
set to {1, ..., m} such that the sums of labels at the vertices are pairwise
distinct (Hartsfield-Ringel, 1990).  For a digraph the sum at a vertex is
(incoming arc labels) - (outgoing arc labels); digons (both arcs between a
pair) are allowed.

Reference: Gao & Shan, "Proof of the Antimagic Labeling Conjecture for
Graphs and Digraphs of Large Order", arXiv:2612.27761 (submitted
17 Dec 2026): every connected graph and every connected digraph (digons
allowed) of order at least 10**795 is antimagic.

This module is the small-scale counterpart: exhaustive enumeration of
connected labeled graphs / orientations / digraphs with digons, exact
counting of antimagic labelings by pruned backtracking, a fast incremental
swap hill-climber that produces witness labelings far beyond exhaustive
range, and the paper's disconnected counterexamples.

Pure standard library.
"""

from __future__ import annotations

import itertools
import random
from collections import Counter, deque


# --------------------------------------------------------------------------
# Basic sums
# --------------------------------------------------------------------------

def vertex_sums(n, edges, labeling):
    """Undirected vertex sums: sum of incident edge labels."""
    s = [0] * n
    for (u, v), lab in zip(edges, labeling):
        s[u] += lab
        s[v] += lab
    return s


def oriented_sums(n, arcs, labeling):
    """Directed vertex sums: incoming minus outgoing arc labels."""
    s = [0] * n
    for (u, v), lab in zip(arcs, labeling):
        s[v] += lab
        s[u] -= lab
    return s


def sums(n, edges, labeling, directed=False, offsets=None):
    s = oriented_sums(n, edges, labeling) if directed else vertex_sums(n, edges, labeling)
    if offsets is not None:
        s = [a + b for a, b in zip(s, offsets)]
    return s


def collisions(s):
    """Number of vertices whose sum is not unique (n - #distinct sums)."""
    return len(s) - len(set(s))


def is_antimagic(n, edges, labeling, directed=False, offsets=None):
    return collisions(sums(n, edges, labeling, directed, offsets)) == 0


def min_gap(s):
    ss = sorted(s)
    return min(b - a for a, b in zip(ss, ss[1:])) if len(ss) > 1 else None


def degrees(n, edges):
    d = [0] * n
    for u, v in edges:
        d[u] += 1
        d[v] += 1
    return d


def is_connected(n, edges):
    if n == 1:
        return True
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    seen = {0}
    stack = [0]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    return len(seen) == n


# --------------------------------------------------------------------------
# Exact counting / search by pruned backtracking (small m)
# --------------------------------------------------------------------------

def _edge_order(n, edges):
    """Order edges so vertices complete early (high degree first)."""
    d = degrees(n, edges)
    return sorted(range(len(edges)), key=lambda i: -(d[edges[i][0]] + d[edges[i][1]]))


def _backtrack(n, edges, directed=False, offsets=None, want_witness=False):
    """Assign labels m, m-1, ..., 1 to edges one at a time.

    A branch dies when a completed vertex (all incident edges labeled)
    repeats the final sum of another completed vertex.  Returns the exact
    count of antimagic labelings, or one witness labeling (or None).
    """
    m = len(edges)
    deg = degrees(n, edges)
    remaining = deg[:]
    partial = [0] * n
    off = offsets or [0] * n
    done_sums = Counter()
    for v in range(n):
        if deg[v] == 0:
            done_sums[off[v]] += 1
    if any(c > 1 for c in done_sums.values()):
        return None if want_witness else 0
    labeling = [0] * m
    used = [False] * m
    count = 0
    witness = None
    # try edges incident to high-degree vertices first: completes sooner
    cand = _edge_order(n, edges)

    def rec(k):
        nonlocal count, witness
        if want_witness and witness is not None:
            return
        if k == m:
            count += 1
            if want_witness:
                witness = labeling[:]
            return
        lab = m - k
        for i in cand:
            if used[i]:
                continue
            u, v = edges[i]
            du, dv = (-lab, lab) if directed else (lab, lab)
            partial[u] += du
            partial[v] += dv
            remaining[u] -= 1
            remaining[v] -= 1
            used[i] = True
            labeling[i] = lab
            ok = True
            newly = []
            for w in (u, v):
                if remaining[w] == 0:
                    val = partial[w] + off[w]
                    if done_sums[val]:
                        ok = False
                    newly.append(val)
            if len(set(newly)) < len(newly):
                ok = False
            if ok:
                for val in newly:
                    done_sums[val] += 1
                rec(k + 1)
                for val in newly:
                    done_sums[val] -= 1
            used[i] = False
            labeling[i] = 0
            partial[u] -= du
            partial[v] -= dv
            remaining[u] += 1
            remaining[v] += 1
            if want_witness and witness is not None:
                return

    rec(0)
    return witness if want_witness else count


def count_labelings(n, edges, directed=False, offsets=None):
    """Exact number of antimagic labelings (pruned backtracking, m <= ~10)."""
    return _backtrack(n, edges, directed, offsets, want_witness=False)


def exact_find(n, edges, directed=False, offsets=None):
    """One antimagic labeling by exact backtracking, or None if none exists
    (a proof for small m, unlike the hill-climber)."""
    return _backtrack(n, edges, directed, offsets, want_witness=True)


def max_min_gap(n, edges, directed=False):
    """Largest achievable minimum gap between sorted vertex sums (exact,
    brute force over permutations; small m only)."""
    m = len(edges)
    best = None
    for p in itertools.permutations(range(1, m + 1)):
        s = sums(n, edges, p, directed)
        if collisions(s) == 0:
            g = min_gap(s)
            if best is None or g > best:
                best = g
    return best


def min_collisions_bruteforce(n, edges, directed=False):
    m = len(edges)
    best = n
    for p in itertools.permutations(range(1, m + 1)):
        c = collisions(sums(n, edges, p, directed))
        if c < best:
            best = c
            if best == 0:
                break
    return best


# --------------------------------------------------------------------------
# Witness search: incremental swap hill-climbing
# --------------------------------------------------------------------------

class _State:
    """Labeling with O(1) swap evaluation via sum multiplicities."""

    def __init__(self, n, edges, labeling, directed=False, offsets=None):
        self.n = n
        self.edges = edges
        self.lab = labeling[:]
        self.directed = directed
        self.s = sums(n, edges, labeling, directed, offsets)
        self.mult = Counter(self.s)
        self.coll = n - len(self.mult)

    def _delta(self, i, j):
        """Vertex -> sum change if labels of edges i and j are swapped."""
        if i == j:
            return {}
        li, lj = self.lab[i], self.lab[j]
        if li == lj:
            return {}
        d = {}
        for idx, old, new in ((i, li, lj), (j, lj, li)):
            u, v = self.edges[idx]
            if self.directed:
                d[u] = d.get(u, 0) - (new - old)
                d[v] = d.get(v, 0) + (new - old)
            else:
                d[u] = d.get(u, 0) + (new - old)
                d[v] = d.get(v, 0) + (new - old)
        return {w: dv for w, dv in d.items() if dv}

    def swap_cost(self, i, j):
        """Collision count after swapping labels of edges i, j (no commit)."""
        d = self._delta(i, j)
        if not d:
            return self.coll
        # distinct-sum count change over affected vertices only
        before_vals = {self.s[w] for w in d}
        # multiplicity contributed by unaffected vertices
        distinct = len(self.mult)
        for val in before_vals:
            affected = sum(1 for w in d if self.s[w] == val)
            if self.mult[val] == affected:
                distinct -= 1          # value disappears entirely
        after_vals = {self.s[w] + d[w] for w in d}
        for val in after_vals:
            unaffected = self.mult.get(val, 0) - sum(1 for w in d if self.s[w] == val)
            if unaffected == 0:
                distinct += 1          # brand-new value
        return self.n - distinct

    def apply_swap(self, i, j):
        d = self._delta(i, j)
        self.lab[i], self.lab[j] = self.lab[j], self.lab[i]
        for w, dv in d.items():
            old = self.s[w]
            self.mult[old] -= 1
            if self.mult[old] == 0:
                del self.mult[old]
            self.s[w] = old + dv
            self.mult[old + dv] += 1
        self.coll = self.n - len(self.mult)


def find_labeling(n, edges, directed=False, offsets=None, seed=0,
                  restarts=60, steps=4000, targeted=True):
    """Find an antimagic labeling by swap hill-climbing, or return None.

    A returned labeling is a *witness* (checkable in O(m)); None means the
    heuristic failed, not that none exists.  `targeted` picks one swap
    partner among edges incident to a colliding vertex.
    """
    m = len(edges)
    if m == 0:
        return [] if n <= 1 else None
    rng = random.Random(seed)
    incident = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        incident[u].append(i)
        incident[v].append(i)
    base = list(range(1, m + 1))
    for _ in range(restarts):
        lab = base[:]
        rng.shuffle(lab)
        st = _State(n, edges, lab, directed, offsets)
        if st.coll == 0:
            return st.lab
        for _step in range(steps):
            if targeted and rng.random() < 0.8:
                bad = [w for w in range(n) if st.mult[st.s[w]] > 1]
                w = rng.choice(bad)
                i = rng.choice(incident[w])
            else:
                i = rng.randrange(m)
            j = rng.randrange(m)
            if i == j:
                continue
            c = st.swap_cost(i, j)
            if c < st.coll or (c == st.coll and rng.random() < 0.3):
                st.apply_swap(i, j)
                if st.coll == 0:
                    return st.lab
    return None


def random_labeling_stats(n, edges, directed=False, trials=20000, seed=1):
    """Fraction of uniformly random labelings that are antimagic, plus
    mean collision count."""
    m = len(edges)
    rng = random.Random(seed)
    lab = list(range(1, m + 1))
    hit = 0
    coll_total = 0
    for _ in range(trials):
        rng.shuffle(lab)
        c = collisions(sums(n, edges, lab, directed))
        coll_total += c
        if c == 0:
            hit += 1
    return hit / trials, coll_total / trials


# --------------------------------------------------------------------------
# Enumeration of small graphs / digraphs
# --------------------------------------------------------------------------

def all_connected_labeled(n):
    """All connected labeled graphs on vertices 0..n-1 (edge lists)."""
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    out = []
    for mask in range(1 << len(pairs)):
        edges = [pairs[k] for k in range(len(pairs)) if mask >> k & 1]
        if is_connected(n, edges):
            out.append(edges)
    return out


def all_digraphs(n, digons=False):
    """All connected digraphs on n labeled vertices.

    Without digons each pair is absent / -> / <- (orientations of graphs);
    with digons a fourth state adds both arcs.
    """
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    states = 4 if digons else 3
    out = []
    for code in itertools.product(range(states), repeat=len(pairs)):
        arcs = []
        for k, c in enumerate(code):
            u, v = pairs[k]
            if c in (1, 3):
                arcs.append((u, v))
            if c in (2, 3):
                arcs.append((v, u))
        if is_connected(n, arcs):
            out.append(arcs)
    return out


def all_labeled_trees(n):
    """All labeled trees on n vertices via Pruefer sequences."""
    if n == 1:
        return [[]]
    if n == 2:
        return [[(0, 1)]]
    out = []
    for seq in itertools.product(range(n), repeat=n - 2):
        deg = [1] * n
        for x in seq:
            deg[x] += 1
        leaves = deque(sorted(v for v in range(n) if deg[v] == 1))
        deg2 = deg[:]
        edges = []
        leaf_set = set(leaves)
        for x in seq:
            leaf = min(leaf_set)
            leaf_set.discard(leaf)
            edges.append((leaf, x))
            deg2[leaf] -= 1
            deg2[x] -= 1
            if deg2[x] == 1:
                leaf_set.add(x)
        a, b = sorted(leaf_set)
        edges.append((a, b))
        out.append(edges)
    return out


# --------------------------------------------------------------------------
# Families
# --------------------------------------------------------------------------

def path(n):
    return n, [(i, i + 1) for i in range(n - 1)]


def cycle(n):
    return n, [(i, (i + 1) % n) for i in range(n)]


def star(n):
    return n, [(0, i) for i in range(1, n)]


def complete(n):
    return n, [(i, j) for i in range(n) for j in range(i + 1, n)]


def complete_bipartite(a, b):
    return a + b, [(i, a + j) for i in range(a) for j in range(b)]


def wheel(n):
    """Wheel on n vertices: hub 0 plus rim cycle 1..n-1."""
    edges = [(0, i) for i in range(1, n)]
    edges += [(i, i + 1) for i in range(1, n - 1)] + [(n - 1, 1)]
    return n, edges


def petersen():
    outer = [(i, (i + 1) % 5) for i in range(5)]
    inner = [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    spokes = [(i, 5 + i) for i in range(5)]
    return 10, outer + inner + spokes


def random_tree(n, rng):
    return n, [(rng.randrange(i), i) for i in range(1, n)]


def random_graph(n, p, rng):
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < p]
    # force connectivity with a random spanning tree
    have = set(edges)
    for i in range(1, n):
        u = rng.randrange(i)
        e = (min(u, i), max(u, i))
        if e not in have:
            edges.append(e)
            have.add(e)
    return n, edges


def random_regular(n, d, rng, swaps=None):
    """Random d-regular simple graph: circulant start + double-edge swaps
    (each swap preserves every degree and simplicity)."""
    if (n * d) % 2 or d >= n:
        raise ValueError("need n*d even and d < n")
    edges = set()
    for jump in range(1, d // 2 + 1):
        for i in range(n):
            u, v = i, (i + jump) % n
            edges.add((min(u, v), max(u, v)))
    if d % 2:
        for i in range(n // 2):
            u, v = i, i + n // 2
            edges.add((min(u, v), max(u, v)))
    edges = list(edges)
    have = set(edges)
    for _ in range(swaps if swaps is not None else 30 * len(edges)):
        i, j = rng.randrange(len(edges)), rng.randrange(len(edges))
        if i == j:
            continue
        (a, b), (c, dd) = edges[i], edges[j]
        if len({a, b, c, dd}) < 4:
            continue
        e1 = (min(a, c), max(a, c))
        e2 = (min(b, dd), max(b, dd))
        if e1 in have or e2 in have:
            continue
        have.discard(edges[i]); have.discard(edges[j])
        edges[i], edges[j] = e1, e2
        have.add(e1); have.add(e2)
    return n, sorted(edges)


# --------------------------------------------------------------------------
# Paper constructions / counterexamples
# --------------------------------------------------------------------------

def bipartite_orientation(n, edges, labeling, part):
    """Paper's trick: orient every bipartite edge from part X to part Y.

    X-sums become negative, Y-sums stay positive, so an antimagic labeling
    of the undirected bipartite graph is antimagic for this orientation.
    `part[v]` is 0 for X, 1 for Y.
    """
    arcs = []
    for (u, v) in edges:
        arcs.append((u, v) if part[u] == 0 else (v, u))
    return arcs, labeling


def t_copies_P3(t):
    """Disjoint union of t paths on 3 vertices: NOT antimagic for t >= 2
    (paper, Introduction).  Leaf sums are exactly {1..2t}, forcing every
    middle sum to 2t+1."""
    edges = []
    for k in range(t):
        edges += [(3 * k, 3 * k + 1), (3 * k + 1, 3 * k + 2)]
    return 3 * t, edges


def directed_path_plus_arcs(t):
    """Directed path x->y->z plus t single-arc components: NOT antimagic
    for any t >= 1 (paper, Introduction)."""
    arcs = [(0, 1), (1, 2)]
    for k in range(t):
        arcs.append((3 + 2 * k, 4 + 2 * k))
    return 3 + 2 * t, arcs


def digon_cycle_plus_pendant(k):
    """Nalliah's digraph: every edge of a k-cycle replaced by a digon, plus
    one pendant arc (antimagic for k = 2, 3 mod 4 by hooked Skolem)."""
    arcs = []
    for i in range(k):
        arcs.append((i, (i + 1) % k))
        arcs.append(((i + 1) % k, i))
    arcs.append((k, 0))
    return k + 1, arcs


def leaf_collision_sources(n, edges, labeling, directed=False):
    """Classify colliding vertex pairs by leaf/nonleaf status.

    Undirected leaves have sums equal to their single edge label, hence
    leaf-leaf collisions are impossible; the paper's three-case proof is
    organised around how many leaves there are.
    """
    deg = degrees(n, edges)
    s = sums(n, edges, labeling, directed)
    by_sum = {}
    for v, val in enumerate(s):
        by_sum.setdefault(val, []).append(v)
    out = Counter()
    for vs in by_sum.values():
        for a, b in itertools.combinations(vs, 2):
            ka = "leaf" if deg[a] == 1 else "nonleaf"
            kb = "leaf" if deg[b] == 1 else "nonleaf"
            out[tuple(sorted((ka, kb)))] += 1
    return out
