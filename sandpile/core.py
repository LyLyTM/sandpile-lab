"""Abelian sandpile on finite graphs with a global sink, exact arithmetic.

Model (standard, self-contained): a graph with one distinguished sink
vertex.  A configuration assigns a nonnegative integer number of chips to
every non-sink vertex.  A vertex v with deg(v) incident edges (counting
edges to the sink and parallel edges) is unstable when it holds at least
deg(v) chips; toppling v sends one chip along each incident edge, chips
sent to the sink disappear.  Stabilization repeats topplings until every
vertex is stable (0 <= c(v) <= deg(v)-1).

Everything here is exact integer arithmetic (plus Fraction where a mean is
reported).  No floating point is used for any claim.

Objects studied:
  * the sandpile group: recurrent configurations under addition followed
    by stabilization, its identity, element orders and exponent;
  * Dhar's burning test as a characterization of recurrence, checked
    against the group orbit by complete census on small graphs;
  * Kirchhoff's theorem: |group| = number of spanning trees, via an exact
    Bareiss determinant of the reduced Laplacian;
  * avalanches (size / area / parallel duration) over the full recurrent
    census of small graphs;
  * the odometer function and the least-action principle, checked by
    brute force;
  * identity configurations on grids, sink placement, and what breaks
    when the sink is removed (closed chip-firing).
"""

from collections import deque
from fractions import Fraction
from itertools import product
from math import gcd


def _lcm(a, b):
    return a // gcd(a, b) * b


class SandpileGraph:
    """Graph with a global sink; parallel edges allowed.

    Vertices are 0..n-1, `sink` is distinguished.  Configurations are
    tuples indexed by position in `self.V` (the non-sink vertices, in
    increasing order).
    """

    def __init__(self, n, edges, sink):
        self.n = n
        self.sink = sink
        self.edges = list(edges)
        self.adj = [[] for _ in range(n)]
        for a, b in self.edges:
            if a == b:
                raise ValueError("loops are not supported")
            self.adj[a].append(b)
            self.adj[b].append(a)
        self.deg = [len(self.adj[v]) for v in range(n)]
        self.V = [v for v in range(n) if v != sink]
        self.idx = {v: i for i, v in enumerate(self.V)}
        if any(self.deg[v] == 0 for v in self.V):
            raise ValueError("isolated non-sink vertex never stabilizes")

    # -- stabilization -------------------------------------------------
    def stabilize(self, c):
        """Return (stable configuration, odometer u) for configuration c.

        u[i] counts how many times vertex V[i] toppled.
        """
        c = list(c)
        u = [0] * len(self.V)
        stack = [v for v in self.V if c[self.idx[v]] >= self.deg[v]]
        in_stack = [False] * self.n
        for v in stack:
            in_stack[v] = True
        while stack:
            v = stack.pop()
            in_stack[v] = False
            i = self.idx[v]
            if c[i] < self.deg[v]:
                continue
            times = c[i] // self.deg[v]
            c[i] -= times * self.deg[v]
            u[i] += times
            for w in self.adj[v]:
                if w == self.sink:
                    continue
                c[self.idx[w]] += times
                if c[self.idx[w]] >= self.deg[w] and not in_stack[w]:
                    stack.append(w)
                    in_stack[w] = True
        return tuple(c), tuple(u)

    def stabilize_sequential(self, c, order):
        """Stabilize toppling one chip-batch at a time following `order`,
        a callable choosing the next unstable vertex from a list.
        Used to check the abelian property against different orders."""
        c = list(c)
        u = [0] * len(self.V)
        while True:
            unstable = [v for v in self.V if c[self.idx[v]] >= self.deg[v]]
            if not unstable:
                return tuple(c), tuple(u)
            v = order(unstable)
            i = self.idx[v]
            c[i] -= self.deg[v]
            u[i] += 1
            for w in self.adj[v]:
                if w != self.sink:
                    c[self.idx[w]] += 1

    def parallel_duration(self, c):
        """Number of parallel toppling rounds needed to stabilize c
        (every unstable vertex topples once per round)."""
        c = list(c)
        rounds = 0
        while True:
            unstable = [v for v in self.V if c[self.idx[v]] >= self.deg[v]]
            if not unstable:
                return rounds
            rounds += 1
            delta = [0] * len(self.V)
            for v in unstable:
                i = self.idx[v]
                delta[i] -= self.deg[v]
                for w in self.adj[v]:
                    if w != self.sink:
                        delta[self.idx[w]] += 1
            c = [c[i] + delta[i] for i in range(len(c))]

    def is_stable(self, c):
        return all(0 <= c[self.idx[v]] < self.deg[v] for v in self.V)

    def max_stable(self):
        return tuple(self.deg[v] - 1 for v in self.V)

    def zero(self):
        return tuple(0 for _ in self.V)

    def unit(self, v):
        c = [0] * len(self.V)
        c[self.idx[v]] = 1
        return tuple(c)

    # -- group ---------------------------------------------------------
    def add(self, a, b):
        return self.stabilize(tuple(x + y for x, y in zip(a, b)))[0]

    def identity(self):
        """Identity of the sandpile group: e = (2m - (2m)^o)^o where
        m is the maximal stable configuration and ^o is stabilization."""
        m = self.max_stable()
        two = tuple(2 * x for x in m)
        s, _ = self.stabilize(two)
        return self.stabilize(tuple(two[i] - s[i] for i in range(len(m))))[0]

    def recurrent_orbit(self):
        """Recurrent configurations as the orbit of the identity under
        adding one chip at each vertex (the group generated by units)."""
        e = self.identity()
        seen = {e}
        frontier = [e]
        gens = [self.unit(v) for v in self.V]
        while frontier:
            cur = frontier.pop()
            for g in gens:
                nxt = self.add(cur, g)
                if nxt not in seen:
                    seen.add(nxt)
                    frontier.append(nxt)
        return seen

    def burning_test(self, c):
        """Dhar's burning test: c (stable) is recurrent iff the fire
        started at the sink burns every vertex, where an unburned vertex
        v burns once c(v) >= number of edges from v to unburned
        vertices."""
        burned = {self.sink}
        changed = True
        while changed:
            changed = False
            for v in self.V:
                if v in burned:
                    continue
                unburned_edges = sum(1 for w in self.adj[v] if w not in burned)
                if c[self.idx[v]] >= unburned_edges:
                    burned.add(v)
                    changed = True
        return len(burned) == self.n

    def all_stable(self):
        return product(*[range(self.deg[v]) for v in self.V])

    def recurrent_census_burning(self):
        return {c for c in self.all_stable() if self.burning_test(c)}

    def pow_element(self, c, k, identity=None):
        """k-fold sum c + ... + c in the sandpile group, by binary
        exponentiation (k >= 0)."""
        e = identity if identity is not None else self.identity()
        result = e
        base = c
        while k:
            if k & 1:
                result = self.add(result, base)
            base = self.add(base, base)
            k >>= 1
        return result

    def element_order(self, c, identity=None, group_size=None):
        """Order of c in the sandpile group.  With group_size given, the
        order is found by dividing out prime factors (exact, fast);
        otherwise by repeated addition."""
        e = identity if identity is not None else self.identity()
        if group_size is None:
            cur = c
            order = 1
            while cur != e:
                cur = self.add(cur, c)
                order += 1
                if order > 10 ** 7:
                    raise RuntimeError("order search runaway")
            return order
        order = group_size
        for p in prime_factors(group_size):
            while order % p == 0 and self.pow_element(c, order // p, e) == e:
                order //= p
        return order

    def group_invariants(self, recurrent=None):
        """(size, exponent, max element order, is_cyclic, order census)
        computed by enumerating the recurrent set."""
        rec = recurrent if recurrent is not None else self.recurrent_orbit()
        e = self.identity()
        census = {}
        exponent = 1
        for c in rec:
            o = self.element_order(c, e, group_size=len(rec))
            census[o] = census.get(o, 0) + 1
            exponent = _lcm(exponent, o)
        return {
            "size": len(rec),
            "exponent": exponent,
            "max_order": max(census),
            "is_cyclic": max(census) == len(rec),
            "order_census": dict(sorted(census.items())),
        }

    # -- Kirchhoff -----------------------------------------------------
    def reduced_laplacian(self):
        k = len(self.V)
        L = [[0] * k for _ in range(k)]
        for v in self.V:
            i = self.idx[v]
            L[i][i] = self.deg[v]
            for w in self.adj[v]:
                if w != self.sink:
                    L[i][self.idx[w]] -= 1
        return L

    def spanning_trees(self):
        return bareiss_det(self.reduced_laplacian())

    # -- avalanches ----------------------------------------------------
    def avalanche(self, c, v):
        """Add one chip at v to stable c; return (size, area, duration):
        total topplings, number of vertices that toppled at least once,
        parallel rounds."""
        start = list(c)
        start[self.idx[v]] += 1
        _, u = self.stabilize(tuple(start))
        return sum(u), sum(1 for x in u if x > 0), self.parallel_duration(tuple(start))


def prime_factors(n):
    """Distinct prime factors of n by trial division."""
    factors = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        factors.append(n)
    return factors


def bareiss_det(matrix):
    """Exact integer determinant by fraction-free Bareiss elimination."""
    n = len(matrix)
    if n == 0:
        return 1
    a = [row[:] for row in matrix]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if a[i][k] != 0), None)
            if swap is None:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // prev
            a[i][k] = 0
        prev = a[k][k]
    return sign * a[n - 1][n - 1]


# -- graph families ----------------------------------------------------

def path_graph(n):
    """Path on n non-sink vertices, sink attached to the last one.
    The full graph is a tree, so the sandpile group is trivial."""
    return SandpileGraph(n + 1, [(i, i + 1) for i in range(n)], n)


def cycle_graph(n):
    """Cycle C_n with the sink attached to vertex 0 by one edge."""
    edges = [(i, (i + 1) % n) for i in range(n)] + [(0, n)]
    return SandpileGraph(n + 1, edges, n)


def complete_graph(n):
    """Complete graph on n non-sink vertices plus a sink joined to all
    of them (the full graph is K_{n+1})."""
    edges = [(i, j) for i in range(n + 1) for j in range(i + 1, n + 1)]
    return SandpileGraph(n + 1, edges, n)


def star_graph(n):
    """Star: center 0 joined to n-1 leaves and to the sink."""
    edges = [(0, i) for i in range(1, n)] + [(0, n)]
    return SandpileGraph(n + 1, edges, n)


def wheel_graph(n):
    """Wheel: rim cycle C_n, hub n, sink n+1 attached to the hub."""
    edges = [(i, (i + 1) % n) for i in range(n)]
    edges += [(i, n) for i in range(n)] + [(n, n + 1)]
    return SandpileGraph(n + 2, edges, n + 1)


def ladder_graph(n):
    """Ladder 2 x n, sink joined to the four corners' outside edges:
    each boundary vertex gets sink edges so every vertex has degree 4
    except... no: sink edges only where the grid boundary would be,
    exactly like grid_graph(2, n)."""
    return grid_graph(2, n)


def grid_graph(rows, cols):
    """rows x cols grid; the sink absorbs chips leaving the rectangle:
    each cell has degree 4, with one sink edge per side facing outside."""
    sink = rows * cols
    edges = []

    def cell(i, j):
        return i * cols + j

    for i in range(rows):
        for j in range(cols):
            if i + 1 < rows:
                edges.append((cell(i, j), cell(i + 1, j)))
            if j + 1 < cols:
                edges.append((cell(i, j), cell(i, j + 1)))
            for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                ni, nj = i + di, j + dj
                if not (0 <= ni < rows and 0 <= nj < cols):
                    edges.append((cell(i, j), sink))
    return SandpileGraph(rows * cols + 1, edges, sink)


def petersen_graph():
    """Petersen graph with the sink attached to vertex 0."""
    edges = [(i, (i + 1) % 5) for i in range(5)]
    edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    edges += [(i, 5 + i) for i in range(5)]
    edges += [(0, 10)]
    return SandpileGraph(11, edges, 10)


def binary_tree_graph(depth):
    """Full binary tree of given depth (root 0), sink attached to root.
    A tree: trivial group, but nontrivial stabilization dynamics."""
    n = 2 ** (depth + 1) - 1
    edges = [(i, 2 * i + 1) for i in range(n) if 2 * i + 1 < n]
    edges += [(i, 2 * i + 2) for i in range(n) if 2 * i + 2 < n]
    edges += [(0, n)]
    return SandpileGraph(n + 1, edges, n)


# -- closed chip-firing (no sink), for the ablation table --------------

def closed_toppling_cycle(n, edges, c, max_steps=100000):
    """Chip-firing on a closed graph (no sink): topple any unstable
    vertex (parallel rounds).  Returns (period, transient) of the
    parallel dynamics, or None if no repeat is seen within max_steps.
    Chip count is conserved, so stabilization can fail forever."""
    if len(c) != n:
        raise ValueError("configuration length must equal n")
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    deg = [len(adj[v]) for v in range(n)]
    seen = {}
    cur = tuple(c)
    step = 0
    while cur not in seen and step <= max_steps:
        seen[cur] = step
        unstable = [v for v in range(n) if cur[v] >= deg[v]]
        if not unstable:
            return (0, step)  # stabilized: period 0
        delta = [0] * n
        for v in unstable:
            delta[v] -= deg[v]
            for w in adj[v]:
                delta[w] += 1
        cur = tuple(cur[i] + delta[i] for i in range(n))
        step += 1
    if cur in seen:
        return (step - seen[cur], seen[cur])
    return None


def mean_fraction(values):
    values = list(values)
    return Fraction(sum(values), len(values))
