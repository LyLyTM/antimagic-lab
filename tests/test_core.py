import itertools
import random
import unittest

from antimagic_lab import core as C


class TestSums(unittest.TestCase):
    def test_undirected_sums(self):
        self.assertEqual(C.vertex_sums(3, [(0, 1), (1, 2)], [1, 2]), [1, 3, 2])

    def test_oriented_sums(self):
        self.assertEqual(C.oriented_sums(3, [(0, 1), (1, 2)], [1, 2]), [-1, -1, 2])

    def test_total_sum_identities(self):
        rng = random.Random(0)
        n, e = C.random_graph(12, 0.4, rng)
        m = len(e)
        lab = list(range(1, m + 1))
        rng.shuffle(lab)
        self.assertEqual(sum(C.vertex_sums(n, e, lab)), m * (m + 1))
        self.assertEqual(sum(C.oriented_sums(n, e, lab)), 0)

    def test_collisions_and_gap(self):
        self.assertEqual(C.collisions([1, 3, 3, 7]), 1)
        self.assertEqual(C.min_gap([1, 4, 9]), 3)


class TestExactCounting(unittest.TestCase):
    def brute(self, n, e, directed=False):
        return sum(
            1 for p in itertools.permutations(range(1, len(e) + 1))
            if C.is_antimagic(n, e, p, directed)
        )

    def test_counts_match_bruteforce(self):
        cases = [C.path(6), C.cycle(6), C.complete(4),
                 C.complete_bipartite(2, 3), C.wheel(5), C.star(7)]
        for n, e in cases:
            self.assertEqual(C.count_labelings(n, e), self.brute(n, e))

    def test_directed_counts_match_bruteforce(self):
        arcs = [(0, 1), (1, 2), (2, 0), (0, 2)]
        self.assertEqual(C.count_labelings(3, arcs, directed=True),
                         self.brute(3, arcs, directed=True))

    def test_known_counts(self):
        self.assertEqual([C.count_labelings(*C.path(n)) for n in range(3, 9)],
                         [2, 2, 6, 16, 92, 352])
        self.assertEqual([C.count_labelings(*C.cycle(n)) for n in range(3, 8)],
                         [6, 8, 30, 96, 644])

    def test_star_every_labeling_antimagic(self):
        for n in range(3, 9):
            self.assertEqual(C.count_labelings(*C.star(n)),
                             C.count_labelings(*C.star(n)))
            import math
            self.assertEqual(C.count_labelings(*C.star(n)), math.factorial(n - 1))

    def test_k2_not_antimagic(self):
        self.assertEqual(C.count_labelings(2, [(0, 1)]), 0)
        self.assertIsNone(C.exact_find(2, [(0, 1)]))

    def test_directed_path_cycle_order3_not_antimagic(self):
        self.assertIsNone(C.exact_find(3, [(0, 1), (1, 2)], directed=True))
        self.assertIsNone(C.exact_find(3, [(0, 1), (1, 2), (2, 0)], directed=True))

    def test_disconnected_counterexamples(self):
        for t in range(2, 5):
            n, e = C.t_copies_P3(t)
            self.assertEqual(C.count_labelings(n, e), 0)
        for t in range(0, 4):
            n, a = C.directed_path_plus_arcs(t)
            self.assertEqual(C.count_labelings(n, a, directed=True), 0)

    def test_two_isolated_vertices(self):
        self.assertEqual(C.count_labelings(5, [(0, 1), (1, 2)]), 0)


class TestEnumeration(unittest.TestCase):
    def test_connected_counts(self):
        self.assertEqual([len(C.all_connected_labeled(n)) for n in range(2, 7)],
                         [1, 4, 38, 728, 26704])

    def test_all_connected_up_to_5_antimagic_except_k2(self):
        for n in range(3, 6):
            for e in C.all_connected_labeled(n):
                lab = C.find_labeling(n, e, seed=1)
                self.assertIsNotNone(lab)
                self.assertTrue(C.is_antimagic(n, e, lab))

    def test_all_orientations_order4_antimagic(self):
        for arcs in C.all_digraphs(4):
            lab = C.find_labeling(4, arcs, directed=True, seed=1)
            self.assertIsNotNone(lab)
            self.assertTrue(C.is_antimagic(4, arcs, lab, directed=True))

    def test_digraphs_order3_failures_are_paths_and_cycles(self):
        fails = []
        for arcs in C.all_digraphs(3):
            if C.exact_find(3, arcs, directed=True) is None:
                fails.append(arcs)
        self.assertEqual(len(fails), 8)  # 6 directed paths + 2 directed cycles

    def test_digon_digraphs_order4_antimagic(self):
        for arcs in C.all_digraphs(4, digons=True):
            lab = C.find_labeling(4, arcs, directed=True, seed=1)
            self.assertIsNotNone(lab, arcs)

    def test_labeled_trees(self):
        self.assertEqual(len(C.all_labeled_trees(6)), 6 ** 4)
        for e in C.all_labeled_trees(6):
            self.assertIsNotNone(C.find_labeling(6, e, seed=1))


class TestHeuristic(unittest.TestCase):
    def test_swap_cost_matches_bruteforce(self):
        rng = random.Random(3)
        n, e = C.random_graph(9, 0.4, rng)
        m = len(e)
        lab = list(range(1, m + 1))
        rng.shuffle(lab)
        for directed in (False, True):
            st = C._State(n, e, lab, directed)
            for _ in range(100):
                i, j = rng.randrange(m), rng.randrange(m)
                c = st.swap_cost(i, j)
                lab2 = st.lab[:]
                lab2[i], lab2[j] = lab2[j], lab2[i]
                self.assertEqual(c, C.collisions(C.sums(n, e, lab2, directed)))
                st.apply_swap(i, j)
                self.assertEqual(st.coll, C.collisions(st.s))

    def test_find_large(self):
        rng = random.Random(5)
        for n, e in [C.random_tree(200, rng), C.random_graph(200, 0.05, rng),
                     C.complete(30)]:
            lab = C.find_labeling(n, e, seed=2)
            self.assertIsNotNone(lab)
            self.assertTrue(C.is_antimagic(n, e, lab))

    def test_find_with_offsets(self):
        rng = random.Random(6)
        n, e = C.complete(9)
        off = [rng.randint(-100, 100) for _ in range(n)]
        lab = C.find_labeling(n, e, offsets=off, seed=2)
        self.assertIsNotNone(lab)
        self.assertTrue(C.is_antimagic(n, e, lab, offsets=off))

    def test_bipartite_orientation_trick(self):
        n, e = C.complete_bipartite(3, 4)
        lab = C.find_labeling(n, e, seed=1)
        part = [0] * 3 + [1] * 4
        arcs, lab2 = C.bipartite_orientation(n, e, lab, part)
        self.assertTrue(C.is_antimagic(n, arcs, lab2, directed=True))
        s = C.oriented_sums(n, arcs, lab2)
        self.assertTrue(all(x < 0 for x in s[:3]))
        self.assertTrue(all(x > 0 for x in s[3:]))

    def test_leaf_leaf_collisions_impossible_undirected(self):
        rng = random.Random(8)
        n, e = C.random_tree(40, rng)
        m = len(e)
        for _ in range(200):
            lab = list(range(1, m + 1))
            rng.shuffle(lab)
            src = C.leaf_collision_sources(n, e, lab)
            self.assertEqual(src.get(("leaf", "leaf"), 0), 0)

    def test_digon_two_vertices(self):
        arcs = [(0, 1), (1, 0)]
        self.assertEqual(C.count_labelings(2, arcs, directed=True), 2)

    def test_random_regular(self):
        rng = random.Random(9)
        n, e = C.random_regular(20, 3, rng)
        self.assertTrue(all(d == 3 for d in C.degrees(n, e)))
        self.assertIsNotNone(C.find_labeling(n, e, seed=1))


if __name__ == "__main__":
    unittest.main()
