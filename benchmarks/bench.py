"""Benchmark / census tables for sandpile-lab.  Run: python3 -m benchmarks.bench

Every number printed is exact (integers and Fractions).  Decimals in
parentheses are only a reading aid.
"""

import random
from collections import Counter
from fractions import Fraction
from itertools import product

from sandpile.core import (
    SandpileGraph,
    closed_toppling_cycle,
    complete_graph,
    cycle_graph,
    grid_graph,
    path_graph,
    petersen_graph,
    star_graph,
    wheel_graph,
)

FAMILIES = [
    ("path4", path_graph(4)),
    ("star5", star_graph(5)),
    ("cycle5", cycle_graph(5)),
    ("cycle8", cycle_graph(8)),
    ("K3+sink", complete_graph(3)),
    ("K4+sink", complete_graph(4)),
    ("K5+sink", complete_graph(5)),
    ("wheel5", wheel_graph(5)),
    ("grid2x2", grid_graph(2, 2)),
    ("grid2x3", grid_graph(2, 3)),
    ("grid3x3", grid_graph(3, 3)),
    ("petersen", petersen_graph()),
]


def table1_kirchhoff():
    print("== 1. |sandpile group| vs spanning trees (Kirchhoff), identity ==")
    for name, g in FAMILIES:
        trees = g.spanning_trees()
        if trees <= 3000:
            rec = len(g.recurrent_orbit())
            check = "orbit=%d %s" % (rec, "OK" if rec == trees else "MISMATCH")
        else:
            check = "orbit skipped (large)"
        print("  %-9s V=%2d trees=%7d  %-22s identity=%s"
              % (name, len(g.V), trees, check, g.identity()))


def table2_burning():
    print("== 2. Dhar burning test vs group orbit, full stable census ==")
    for name, g in FAMILIES:
        total = 1
        for v in g.V:
            total *= g.deg[v]
        if total > 300000:
            print("  %-9s stable=%d skipped" % (name, total))
            continue
        burn = g.recurrent_census_burning()
        line = "  %-9s stable=%6d recurrent=%6d fraction=%s (%0.4f)" % (
            name, total, len(burn), Fraction(len(burn), total), len(burn) / total)
        if len(burn) <= 3000:
            line += "  orbit agrees: %s" % (burn == g.recurrent_orbit())
        print(line)


def table3_group_structure():
    print("== 3. Group structure: exponent, cyclic?, element-order census ==")
    for name, g in FAMILIES:
        if g.spanning_trees() > 3000:
            continue
        inv = g.group_invariants()
        print("  %-9s size=%5d exponent=%5d cyclic=%-5s orders=%s"
              % (name, inv["size"], inv["exponent"], inv["is_cyclic"],
                 inv["order_census"]))


def table4_abelian():
    print("== 4. Abelian property: final config + odometer vs toppling order ==")
    rng = random.Random(20261225)
    trials = 0
    for name, g in [("grid3x3", grid_graph(3, 3)), ("K5+sink", complete_graph(5)),
                    ("petersen", petersen_graph()), ("wheel6", wheel_graph(6))]:
        for _ in range(60):
            c = tuple(rng.randrange(0, 40) for _ in g.V)
            ref = g.stabilize(c)
            for chooser in (lambda u: u[0], lambda u: u[-1],
                            lambda u: rng.choice(u)):
                got = g.stabilize_sequential(c, chooser)
                assert got == ref, (name, c, got, ref)
                trials += 1
        print("  %-9s 60 configs x 3 orders identical" % name)
    print("  total order checks: %d, 0 disagreements" % trials)


def table5_least_action():
    print("== 5. Least action: odometer is the pointwise-minimal feasible u ==")
    # u feasible for c if c - L u is stable (componentwise 0..deg-1);
    # brute-force every u in a box and compare with the true odometer.
    checked = 0
    for name, g, hi in [("cycle4", cycle_graph(4), 4),
                        ("grid2x2", grid_graph(2, 2), 4),
                        ("K3+sink", complete_graph(3), 5)]:
        L = g.reduced_laplacian()
        k = len(g.V)
        for c in product(range(hi), repeat=k):
            final, u = g.stabilize(c)
            feasible = []
            for cand in product(*[range(u[i] + 2) for i in range(k)]):
                rest = tuple(c[i] - sum(L[i][j] * cand[j] for j in range(k))
                             for i in range(k))
                if g.is_stable(rest):
                    feasible.append(cand)
            # least action: u is feasible and pointwise <= every feasible
            assert u in feasible, (name, c, u, feasible)
            assert all(all(f[i] >= u[i] for i in range(k)) for f in feasible), \
                (name, c, u, feasible)
            assert final == tuple(c[i] - sum(L[i][j] * u[j] for j in range(k))
                                  for i in range(k))
            checked += 1
        print("  %-9s all configs in [0,%d]^%d, cand_i<=u_i+1: odometer is "
              "pointwise-min feasible" % (name, hi - 1, k))
    print("  total configs brute-forced: %d" % checked)


def table6_avalanches():
    print("== 6. Avalanches over the full recurrent census (add 1 chip) ==")
    for name, g in [("grid2x2", grid_graph(2, 2)), ("grid2x3", grid_graph(2, 3)),
                    ("K4+sink", complete_graph(4)), ("cycle8", cycle_graph(8)),
                    ("wheel5", wheel_graph(5))]:
        rec = list(g.recurrent_census_burning())
        sizes, durs = Counter(), Counter()
        per_vertex = []
        for v in g.V:
            tot = 0
            for c in rec:
                s, _a, d = g.avalanche(c, v)
                sizes[s] += 1
                durs[d] += 1
                tot += s
            per_vertex.append(Fraction(tot, len(rec)))
        total = sum(sizes.values())
        mean = Fraction(sum(s * n for s, n in sizes.items()), total)
        print("  %-9s rec=%5d mean size=%s (%0.4f) P(size=0)=%s max size=%d "
              "max duration=%d" % (name, len(rec), mean, float(mean),
                                   Fraction(sizes[0], total), max(sizes),
                                   max(durs)))
        print("            per-vertex mean size: %s" % (per_vertex,))
        print("            size census: %s" % sorted(sizes.items()))


def table7_grid_identity():
    print("== 7. Identity configuration on n x n grids ==")
    for n in range(2, 11):
        g = grid_graph(n, n)
        e = g.identity()
        sym = all(e[i * n + j] == e[j * n + i] == e[(n - 1 - i) * n + j]
                  == e[i * n + (n - 1 - j)]
                  for i in range(n) for j in range(n))
        print("  n=%2d value census=%s sum=%3d dihedral-symmetric=%s"
              % (n, dict(sorted(Counter(e).items())), sum(e), sym))
    g = grid_graph(5, 5)
    e = g.identity()
    print("  5x5 identity pattern:")
    for i in range(5):
        print("    " + " ".join(str(e[i * 5 + j]) for j in range(5)))


def table8_chip_pile():
    print("== 8. One big pile at the center of an n x n grid ==")
    for n, chips in [(5, 100), (9, 324), (15, 900), (25, 2500), (25, 10000)]:
        g = grid_graph(n, n)
        c = [0] * (n * n)
        c[(n // 2) * n + n // 2] = chips
        final, u = g.stabilize(tuple(c))
        print("  grid %2dx%-2d chips=%6d total topplings=%8d support=%4d "
              "max odometer=%5d chips remaining=%5d lost to sink=%5d"
              % (n, n, chips, sum(u), sum(1 for x in u if x > 0), max(u),
                 sum(final), chips - sum(final)))


def table9_sink_placement():
    print("== 9. Sink placement on C8: same cycle, different sink edges ==")
    def cycle_with_sink_edges(attach):
        edges = [(i, (i + 1) % 8) for i in range(8)] + [(v, 8) for v in attach]
        return SandpileGraph(9, edges, 8)
    for attach in ([0], [0, 0], [0, 4], [0, 2, 4, 6], list(range(8))):
        g = cycle_with_sink_edges(attach)
        inv = g.group_invariants()
        print("  sink edges at %-18s trees=%5d exponent=%4d cyclic=%-5s "
              "identity=%s" % (attach, g.spanning_trees(), inv["exponent"],
                               inv["is_cyclic"], g.identity()))


def table10_no_sink():
    print("== 10. Ablation: remove the sink (closed chip-firing, parallel) ==")
    cases = [
        ("C5, all 2s", 5, [(i, (i + 1) % 5) for i in range(5)], (2, 2, 2, 2, 2)),
        ("C5, one 3", 5, [(i, (i + 1) % 5) for i in range(5)], (3, 0, 0, 0, 0)),
        ("K4, all 3s", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)],
         (3, 3, 3, 3)),
        ("path4, pile 5 at end", 4, [(0, 1), (1, 2), (2, 3)], (5, 0, 0, 0)),
        ("C6, alternating 2/0", 6, [(i, (i + 1) % 6) for i in range(6)],
         (2, 0, 2, 0, 2, 0)),
    ]
    for name, n, edges, c in cases:
        period, transient = closed_toppling_cycle(n, edges, c)
        what = ("stabilizes after %d rounds" % transient if period == 0
                else "never stabilizes: period %d after transient %d"
                     % (period, transient))
        print("  %-22s chips=%d  %s" % (name, sum(c), what))
    print("  (with a sink every configuration stabilizes; without one,")
    print("   chip conservation can force eternal toppling)")


def main():
    table1_kirchhoff()
    table2_burning()
    table3_group_structure()
    table4_abelian()
    table5_least_action()
    table6_avalanches()
    table7_grid_identity()
    table8_chip_pile()
    table9_sink_placement()
    table10_no_sink()


if __name__ == "__main__":
    main()
