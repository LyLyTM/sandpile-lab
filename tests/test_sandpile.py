import random
import unittest
from collections import Counter
from fractions import Fraction
from itertools import product

from sandpile.core import (
    SandpileGraph,
    bareiss_det,
    binary_tree_graph,
    closed_toppling_cycle,
    complete_graph,
    cycle_graph,
    grid_graph,
    path_graph,
    petersen_graph,
    prime_factors,
    star_graph,
    wheel_graph,
)


class TestStabilization(unittest.TestCase):
    def test_stable_unchanged(self):
        g = grid_graph(3, 3)
        c = (2, 1, 2, 1, 0, 1, 2, 1, 2)
        final, u = g.stabilize(c)
        self.assertEqual(final, c)
        self.assertEqual(u, (0,) * 9)

    def test_single_topple(self):
        g = cycle_graph(4)  # degrees 3,2,2,2; sink attached to 0
        final, u = g.stabilize((3, 0, 0, 0))
        # vertex 0 topples once: chips to 1, 3 and the sink
        self.assertEqual(final, (0, 1, 0, 1))
        self.assertEqual(u, (1, 0, 0, 0))

    def test_chips_lost_only_to_sink(self):
        g = grid_graph(3, 3)
        c = (10,) * 9
        final, u = g.stabilize(c)
        self.assertTrue(g.is_stable(final))
        # final = c - L u exactly
        L = g.reduced_laplacian()
        for i in range(9):
            self.assertEqual(final[i],
                             c[i] - sum(L[i][j] * u[j] for j in range(9)))

    def test_abelian_orders(self):
        rng = random.Random(7)
        for g in (grid_graph(3, 3), complete_graph(4), petersen_graph()):
            for _ in range(25):
                c = tuple(rng.randrange(0, 30) for _ in g.V)
                ref = g.stabilize(c)
                self.assertEqual(g.stabilize_sequential(c, lambda u: u[0]), ref)
                self.assertEqual(g.stabilize_sequential(c, lambda u: u[-1]), ref)
                self.assertEqual(
                    g.stabilize_sequential(c, lambda u: rng.choice(u)), ref)

    def test_parallel_duration(self):
        g = cycle_graph(4)
        self.assertEqual(g.parallel_duration((0, 0, 0, 0)), 0)
        self.assertEqual(g.parallel_duration((3, 0, 0, 0)), 1)
        # pile at the vertex opposite the sink takes several rounds
        self.assertGreater(g.parallel_duration((0, 0, 20, 0)), 1)


class TestGroup(unittest.TestCase):
    def test_identity_known_values(self):
        self.assertEqual(path_graph(4).identity(), (0, 1, 1, 1))
        self.assertEqual(cycle_graph(5).identity(), (2, 1, 1, 1, 1))
        self.assertEqual(complete_graph(4).identity(), (3, 3, 3, 3))
        self.assertEqual(grid_graph(3, 3).identity(),
                         (2, 1, 2, 1, 0, 1, 2, 1, 2))
        self.assertEqual(star_graph(5).identity(), (4, 0, 0, 0, 0))

    def test_identity_axioms_and_inverses(self):
        for g in (cycle_graph(6), complete_graph(3), grid_graph(2, 2),
                  wheel_graph(5)):
            e = g.identity()
            rec = g.recurrent_orbit()
            for c in rec:
                self.assertEqual(g.add(e, c), c)
                self.assertEqual(g.add(c, e), c)
                # inverse exists inside the recurrent set
                self.assertTrue(any(g.add(c, d) == e for d in rec))

    def test_associativity_commutativity_sample(self):
        rng = random.Random(11)
        g = grid_graph(2, 3)
        rec = list(g.recurrent_orbit())
        for _ in range(200):
            a, b, c = (rng.choice(rec) for _ in range(3))
            self.assertEqual(g.add(a, b), g.add(b, a))
            self.assertEqual(g.add(g.add(a, b), c), g.add(a, g.add(b, c)))

    def test_kirchhoff_counts(self):
        known = [
            (path_graph(4), 1), (star_graph(5), 1), (binary_tree_graph(3), 1),
            (cycle_graph(8), 8), (complete_graph(3), 16),
            (complete_graph(4), 125), (complete_graph(5), 1296),
            (wheel_graph(5), 121), (grid_graph(2, 2), 192),
            (grid_graph(2, 3), 2415), (grid_graph(3, 3), 100352),
            (petersen_graph(), 2000),
        ]
        for g, trees in known:
            self.assertEqual(g.spanning_trees(), trees)
            if trees <= 3000:
                self.assertEqual(len(g.recurrent_orbit()), trees)

    def test_burning_equals_orbit(self):
        for g in (path_graph(4), cycle_graph(6), complete_graph(3),
                  grid_graph(2, 2), grid_graph(2, 3), wheel_graph(5),
                  petersen_graph()):
            self.assertEqual(g.recurrent_census_burning(),
                             g.recurrent_orbit())

    def test_group_invariants(self):
        inv = grid_graph(2, 3).group_invariants()
        self.assertEqual(inv["size"], 2415)
        self.assertTrue(inv["is_cyclic"])
        self.assertEqual(inv["exponent"], 2415)
        inv = complete_graph(4).group_invariants()
        self.assertEqual(inv["exponent"], 5)
        self.assertEqual(inv["order_census"], {1: 1, 5: 124})
        inv = cycle_graph(8).group_invariants()
        self.assertTrue(inv["is_cyclic"])
        self.assertEqual(inv["order_census"], {1: 1, 2: 1, 4: 2, 8: 4})

    def test_element_order_fast_matches_naive(self):
        g = grid_graph(2, 2)
        e = g.identity()
        rec = g.recurrent_orbit()
        for c in rec:
            self.assertEqual(g.element_order(c, e, group_size=len(rec)),
                             g.element_order(c, e))

    def test_unit_orders_grid23(self):
        g = grid_graph(2, 3)
        e = g.identity()
        orders = [g.element_order(g.add(e, g.unit(v)), e, group_size=2415)
                  for v in g.V]
        self.assertEqual(orders, [2415, 161, 2415, 2415, 161, 2415])


class TestAvalanches(unittest.TestCase):
    def test_mean_sizes_exact(self):
        cases = [(grid_graph(2, 2), Fraction(1, 2)),
                 (grid_graph(2, 3), Fraction(13, 21)),
                 (complete_graph(4), Fraction(1, 1)),
                 (cycle_graph(8), Fraction(53, 4))]
        for g, expected in cases:
            rec = list(g.recurrent_census_burning())
            total = sum(g.avalanche(c, v)[0] for c in rec for v in g.V)
            self.assertEqual(Fraction(total, len(rec) * len(g.V)), expected)

    def test_avalanche_stays_recurrent(self):
        g = grid_graph(2, 3)
        for c in g.recurrent_census_burning():
            for v in g.V:
                nxt = g.add(c, g.unit(v))
                self.assertTrue(g.burning_test(nxt))

    def test_no_topple_fraction(self):
        g = complete_graph(4)
        rec = list(g.recurrent_census_burning())
        sizes = Counter(g.avalanche(c, v)[0] for c in rec for v in g.V)
        self.assertEqual(Fraction(sizes[0], sum(sizes.values())),
                         Fraction(3, 5))
        self.assertEqual(max(sizes), 4)


class TestLeastActionAndClosed(unittest.TestCase):
    def test_least_action_bruteforce(self):
        g = cycle_graph(4)
        L = g.reduced_laplacian()
        for c in product(range(4), repeat=4):
            _final, u = g.stabilize(c)
            feasible = [cand for cand in product(*[range(u[i] + 2) for i in range(4)])
                        if g.is_stable(tuple(
                            c[i] - sum(L[i][j] * cand[j] for j in range(4))
                            for i in range(4)))]
            self.assertIn(u, feasible)
            for f in feasible:
                self.assertTrue(all(f[i] >= u[i] for i in range(4)))

    def test_closed_never_stabilizes(self):
        period, _ = closed_toppling_cycle(
            5, [(i, (i + 1) % 5) for i in range(5)], (2, 2, 2, 2, 2))
        self.assertEqual(period, 1)
        period, transient = closed_toppling_cycle(
            4, [(0, 1), (1, 2), (2, 3)], (5, 0, 0, 0))
        self.assertEqual((period, transient), (2, 9))

    def test_closed_can_stabilize(self):
        period, _ = closed_toppling_cycle(
            5, [(i, (i + 1) % 5) for i in range(5)], (3, 0, 0, 0, 0))
        self.assertEqual(period, 0)


class TestHelpers(unittest.TestCase):
    def test_bareiss(self):
        self.assertEqual(bareiss_det([[2, 1], [1, 2]]), 3)
        self.assertEqual(bareiss_det([[0, 1], [1, 0]]), -1)
        self.assertEqual(bareiss_det([[1, 2], [2, 4]]), 0)
        self.assertEqual(bareiss_det([]), 1)

    def test_prime_factors(self):
        self.assertEqual(prime_factors(2415), [3, 5, 7, 23])
        self.assertEqual(prime_factors(1), [])
        self.assertEqual(prime_factors(97), [97])

    def test_parallel_edges_and_sink(self):
        # two parallel sink edges at vertex 0 of C8: identity unchanged,
        # group doubles but exponent stays 8
        edges = [(i, (i + 1) % 8) for i in range(8)] + [(0, 8), (0, 8)]
        g = SandpileGraph(9, edges, 8)
        self.assertEqual(g.spanning_trees(), 16)
        self.assertEqual(g.identity(), cycle_graph(8).identity())
        self.assertEqual(g.group_invariants()["exponent"], 8)


if __name__ == "__main__":
    unittest.main()
