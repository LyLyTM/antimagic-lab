"""Benchmark / exploration tables for antimagic-lab (15 tables).

Run: python3 benchmarks/bench_antimagic.py
"""
import itertools
import math
import random
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from antimagic_lab import core as C

rng = random.Random(20261220)


def table(title):
    print(f"\n== {title} ==")


def main():
    t_start = time.time()

    table("1. Connected labeled graphs: antimagic witness exists?")
    for n in range(2, 7):
        gs = C.all_connected_labeled(n)
        ok = sum(1 for e in gs if C.find_labeling(n, e, seed=1))
        print(f"n={n}: {ok}/{len(gs)} antimagic (only K2 fails)")

    table("2. All orientations (connected digraphs, no digons)")
    for n in (3, 4, 5):
        ds = C.all_digraphs(n)
        if n == 3:
            fails = [a for a in ds if C.exact_find(n, a, directed=True) is None]
        else:
            fails = [a for a in ds if not C.find_labeling(n, a, directed=True, seed=1)]
        kinds = Counter(len(a) for a in fails)
        print(f"n={n}: {len(ds) - len(fails)}/{len(ds)} antimagic; "
              f"failures by arc count {dict(kinds)}")

    table("3. All connected digraphs WITH digons + random larger")
    for n in (2, 3, 4):
        ds = C.all_digraphs(n, digons=True)
        if n == 3:
            fails = [a for a in ds if C.exact_find(n, a, directed=True) is None]
        else:
            fails = [a for a in ds if not C.find_labeling(n, a, directed=True, seed=1)]
        print(f"n={n}: {len(ds) - len(fails)}/{len(ds)} antimagic")
    for n in (8, 12, 20):
        tot = ok = 0
        for t in range(300):
            arcs = []
            for i in range(n):
                for j in range(i + 1, n):
                    r = rng.random()
                    if r < 0.15:
                        arcs.append((i, j))
                    elif r < 0.30:
                        arcs.append((j, i))
                    elif r < 0.40:
                        arcs += [(i, j), (j, i)]
            if not C.is_connected(n, arcs):
                continue
            tot += 1
            ok += C.find_labeling(n, arcs, directed=True, seed=t) is not None
        print(f"random digon digraphs n={n}: {ok}/{tot} witness found")

    table("4. Exact counts of antimagic labelings by family")
    fams = [("path", C.path, range(3, 10)), ("cycle", C.cycle, range(3, 9)),
            ("star", C.star, range(3, 10)), ("complete", C.complete, range(3, 6))]
    for name, fn, ns in fams:
        row = []
        for n in ns:
            nn, e = fn(n)
            c = C.count_labelings(nn, e)
            row.append(f"n={n}:{c} ({c / math.factorial(len(e)):.3f})")
        print(name, " ".join(row))
    for a, b in [(2, 3), (3, 3), (2, 4)]:
        n, e = C.complete_bipartite(a, b)
        c = C.count_labelings(n, e)
        print(f"K_{a},{b}: {c} ({c / math.factorial(len(e)):.3f})")
    n, e = C.wheel(5)
    c = C.count_labelings(n, e)
    print(f"wheel5: {c} ({c / math.factorial(len(e)):.3f})")

    table("5. Random labeling: probability antimagic / mean collisions")
    cases = [("P20", C.path(20)), ("C20", C.cycle(20)), ("star20", C.star(20)),
             ("K10", C.complete(10)), ("K5,5", C.complete_bipartite(5, 5)),
             ("tree50", C.random_tree(50, rng)),
             ("sparse50", C.random_graph(50, 0.08, rng)),
             ("dense30", C.random_graph(30, 0.5, rng)),
             ("cubic40", C.random_regular(40, 3, rng))]
    for name, (n, e) in cases:
        frac, coll = C.random_labeling_stats(n, e, trials=20000, seed=2)
        print(f"{name}: m={len(e)} P(antimagic)={frac:.4f} mean collisions={coll:.2f}")

    table("6. Hill-climb scaling (witness search)")
    for n in (50, 200, 500, 1000):
        for name, (nn, e) in [("tree", C.random_tree(n, rng)),
                              ("sparse", C.random_graph(n, 3 / n, rng)),
                              ("dense p=0.2", C.random_graph(n, 0.2, rng))]:
            t0 = time.time()
            lab = C.find_labeling(nn, e, seed=3)
            print(f"n={n} {name}: m={len(e)} ok={lab is not None} "
                  f"{time.time() - t0:.2f}s")

    table("7. All labeled trees (Pruefer)")
    for n in (5, 6, 7):
        ts = C.all_labeled_trees(n)
        ok = sum(1 for e in ts if C.find_labeling(n, e, seed=1))
        print(f"n={n}: {ok}/{len(ts)} antimagic")

    table("8. Disconnected counterexamples from the paper (exact)")
    for t in range(1, 5):
        n, e = C.t_copies_P3(t)
        print(f"{t}P3: count={C.count_labelings(n, e)} "
              f"min collisions={C.min_collisions_bruteforce(n, e)}")
    for t in range(0, 4):
        n, a = C.directed_path_plus_arcs(t)
        print(f"directed P3 + {t} arcs: count={C.count_labelings(n, a, directed=True)}")
    print("K2 + K2:", C.count_labelings(4, [(0, 1), (2, 3)]),
          " two isolated + P3:", C.count_labelings(5, [(0, 1), (1, 2)]))

    table("9. Bipartite orientation trick + antimagic orientations")
    for a, b in [(2, 3), (3, 4), (5, 5), (1, 9)]:
        n, e = C.complete_bipartite(a, b)
        lab = C.find_labeling(n, e, seed=1)
        arcs, lab2 = C.bipartite_orientation(n, e, lab, [0] * a + [1] * b)
        print(f"K_{a},{b}: undirected witness -> orientation antimagic "
              f"{C.is_antimagic(n, arcs, lab2, directed=True)}")
    n, e = C.petersen()
    ok = 0
    for mask in range(1 << len(e)):
        arcs = [(u, v) if mask >> k & 1 else (v, u) for k, (u, v) in enumerate(e)]
        ok += C.find_labeling(n, arcs, directed=True, seed=mask,
                              restarts=10, steps=1000) is not None
    print(f"Petersen: {ok}/{1 << len(e)} orientations antimagic")

    table("10. Where do collisions live? (random labeling, leaf structure)")
    for name, (n, e) in [("star30", C.star(30)),
                         ("tree60", C.random_tree(60, rng)),
                         ("path60", C.path(60)),
                         ("sparse60", C.random_graph(60, 0.05, rng)),
                         ("dense60", C.random_graph(60, 0.3, rng))]:
        tot = Counter()
        m = len(e)
        for _ in range(2000):
            lab = list(range(1, m + 1))
            rng.shuffle(lab)
            tot.update(C.leaf_collision_sources(n, e, lab))
        leaves = sum(1 for d in C.degrees(n, e) if d == 1)
        print(f"{name}: leaves={leaves}/{n} colliding pairs per labeling "
              f"leaf-leaf={tot.get(('leaf', 'leaf'), 0) / 2000:.2f} "
              f"leaf-nonleaf={tot.get(('leaf', 'nonleaf'), 0) / 2000:.2f} "
              f"nonleaf-nonleaf={tot.get(('nonleaf', 'nonleaf'), 0) / 2000:.2f}")

    table("11. Minimum gap between vertex sums")
    for name, (n, e) in [("P8", C.path(8)), ("C8", C.cycle(8)),
                         ("K4", C.complete(4)), ("star8", C.star(8)),
                         ("K2,3", C.complete_bipartite(2, 3))]:
        print(f"{name}: max achievable min-gap = {C.max_min_gap(n, e)} (exact)")
    for name, (n, e) in [("K20", C.complete(20)), ("tree100", C.random_tree(100, rng))]:
        gaps = []
        for t in range(50):
            lab = C.find_labeling(n, e, seed=t)
            gaps.append(C.min_gap(C.vertex_sums(n, e, lab)))
        print(f"{name}: min-gap of found witnesses min={min(gaps)} "
              f"median={sorted(gaps)[len(gaps) // 2]} max={max(gaps)}")

    table("12. Regular graphs and their orientations")
    for name, (n, e) in [("C9 (2-reg)", C.cycle(9)), ("K6 (5-reg)", C.complete(6)),
                         ("Petersen (3-reg)", C.petersen()),
                         ("cubic30", C.random_regular(30, 3, rng)),
                         ("4-reg30", C.random_regular(30, 4, rng)),
                         ("6-reg30", C.random_regular(30, 6, rng))]:
        lab = C.find_labeling(n, e, seed=1)
        arcs = [(u, v) if rng.random() < 0.5 else (v, u) for u, v in e]
        lab2 = C.find_labeling(n, arcs, directed=True, seed=1)
        print(f"{name}: undirected ok={lab is not None} "
              f"random orientation ok={lab2 is not None}")

    table("13. Prescribed offsets (Deng-Yu flavour): sums + offset distinct")
    for name, mk in [("K9", lambda: C.complete(9)),
                     ("tree30", lambda: C.random_tree(30, rng)),
                     ("sparse30", lambda: C.random_graph(30, 0.15, rng))]:
        for A in (0, 10, 100, 10000):
            ok = 0
            for t in range(30):
                n, e = mk()
                off = [rng.randint(-A, A) for _ in range(n)]
                ok += C.find_labeling(n, e, offsets=off, seed=t) is not None
            print(f"{name} offsets in [-{A},{A}]: {ok}/30 witness found")

    table("14. Swap dynamics: targeted vs untargeted hill-climbing")
    for name, (n, e) in [("tree80", C.random_tree(80, rng)),
                         ("sparse80", C.random_graph(80, 0.06, rng)),
                         ("K16", C.complete(16))]:
        for targeted in (True, False):
            t0 = time.time()
            ok = sum(1 for t in range(30)
                     if C.find_labeling(n, e, seed=t, targeted=targeted))
            print(f"{name} targeted={targeted}: {ok}/30 in {time.time() - t0:.2f}s")

    table("15. Nalliah digon cycle + pendant; sum-range structure")
    for k in range(3, 11):
        n, arcs = C.digon_cycle_plus_pendant(k)
        lab = C.find_labeling(n, arcs, directed=True, seed=1)
        print(f"digon C{k} + pendant arc: antimagic witness {lab is not None} "
              f"(k mod 4 = {k % 4})")
    for name, (n, e) in [("P10", C.path(10)), ("K8", C.complete(8)),
                         ("star10", C.star(10))]:
        lab = C.find_labeling(n, e, seed=1)
        s = C.vertex_sums(n, e, lab)
        print(f"{name}: witness sums min={min(s)} max={max(s)} "
              f"total={sum(s)} = m(m+1)={len(e) * (len(e) + 1)}")

    print(f"\ntotal {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()
