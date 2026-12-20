"""Exact maximum orientable genus of Eulerian digraphs.

Model (directed embeddings, Bonnington-Conder-McKenna-Morton style, as
studied in arXiv:2612.27829, Yichao Chen, *The Maximum Orientable Genus
of an Eulerian Digraph*, submitted 17 Dec 2026).

An Eulerian digraph D has indeg(v) = outdeg(v) at every vertex and a
connected underlying graph.  A *directed embedding* is an orientable
cellular embedding whose rotation at every vertex alternates incoming
and outgoing arcs; then every face boundary is a directed closed walk:
the clockwise faces (profaces) traverse arcs forward, the
counterclockwise faces (antifaces) traverse arcs backward, so reversing
an antiface also gives a directed circuit.

Two independent encodings are implemented and cross-checked:

1. Rotation systems: at each vertex a cyclic alternating order of the
   incident arc-ends.  Face tracing follows the standard rule
   (arrive along a dart, leave by the next dart in the rotation after
   the reverse dart).
2. Transition pairs (P, R): P and R are bijections in-arcs -> out-arcs
   at every vertex (P = proface successor, R = antiface successor read
   in the forward direction).  The pair comes from a rotation system
   iff R^{-1} P is a single cycle on the in-arcs of every vertex.
   Profaces are the circuits of the global transition a |-> P[a] and
   antifaces those of a |-> R[a], so with f = #profaces + #antifaces,
   Euler's formula n - m + f = 2 - 2g gives the genus.

For a pair (P, Q) of directed Eulerian circuits, viewed as transition
systems, the paper defines the *parity defect*

    xi(P, Q) = #{v : c_v(P, Q) is even},

where c_v(P, Q) is the number of cycles of P_v^{-1} Q_v on the in-arcs
of v (equivalently sgn(P_v^{-1} Q_v) != (-1)^{d_v-1}), and
xi_D = min xi(P, Q).  Theorem 3 of the paper states

    gamma_M(D) = (beta(D) - 1 - xi_D) / 2,   min #faces = 2 + xi_D,

with beta(D) = m - n + 1; D is upper-embeddable iff xi_D <= 1.
With the clockwise faces P prescribed (Corollary 2.3),
gamma_M(D | P) = (beta(D) - c(P) - xi(P)) / 2 where
xi(P) = min_Q xi(P, Q); and vertex amalgamation satisfies
gamma_M(D) = sum gamma_M(D_i) + floor((k - 1 + s) / 2) for a suitable
count s of defect vertices at the amalgamation (Theorem 3.1).

The lab verifies all of these by brute force on every digraph it can
enumerate, and additionally checks that the *cycle defect*
S(P, Q) = sum_v (c_v(P, Q) - 1) has the same minimum as xi, that
xi(P, P) equals the number of even-degree vertices (so all-odd degree
implies upper-embeddable), and that xi depends on P, Q only through
per-vertex permutation signs, so xi_D can be computed from at most
2^n sign patterns instead of all pairs of Eulerian circuits.

Standard library only; all counts are exact integers.
"""

from collections import Counter
from itertools import permutations, product
import math
import random


# ----------------------------------------------------------------------
# Basic digraph utilities.  A digraph is (n, arcs) with arcs a tuple of
# (tail, head) pairs; parallel arcs and loops are allowed and arcs are
# labelled by their index.
# ----------------------------------------------------------------------

def make_digraph(n, arcs):
    arcs = tuple((int(u), int(v)) for u, v in arcs)
    for u, v in arcs:
        if not (0 <= u < n and 0 <= v < n):
            raise ValueError("arc endpoint out of range")
    return (n, arcs)


def in_out_arcs(digraph):
    n, arcs = digraph
    ins = [[] for _ in range(n)]
    outs = [[] for _ in range(n)]
    for i, (u, v) in enumerate(arcs):
        outs[u].append(i)
        ins[v].append(i)
    return ins, outs


def is_eulerian(digraph):
    ins, outs = in_out_arcs(digraph)
    return all(len(ins[v]) == len(outs[v]) for v in range(digraph[0]))


def is_connected(digraph):
    """Underlying connectivity on vertices that carry arcs."""
    n, arcs = digraph
    adj = [set() for _ in range(n)]
    used = set()
    for u, v in arcs:
        adj[u].add(v)
        adj[v].add(u)
        used.add(u)
        used.add(v)
    if not used:
        return True
    start = next(iter(used))
    seen = {start}
    stack = [start]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    return seen == used


def check_eulerian_connected(digraph):
    if not is_eulerian(digraph):
        raise ValueError("not Eulerian: indeg != outdeg somewhere")
    if not is_connected(digraph):
        raise ValueError("underlying graph is not connected")
    if not digraph[1]:
        raise ValueError("no arcs")


def perm_cycles(p, elems):
    """Cycles of permutation p (dict) restricted to elems, as lists."""
    seen = set()
    cycles = []
    for e in elems:
        if e in seen:
            continue
        cyc = []
        cur = e
        while cur not in seen:
            seen.add(cur)
            cyc.append(cur)
            cur = p[cur]
        cycles.append(cyc)
    return cycles


def perm_cycle_count(p, elems):
    return len(perm_cycles(p, elems))


# ----------------------------------------------------------------------
# Transition systems: a transition is a tuple, one dict per vertex,
# mapping each in-arc of v to an out-arc of v (a bijection).
# ----------------------------------------------------------------------

def vertex_bijections(ins_v, outs_v):
    for perm in permutations(outs_v):
        yield dict(zip(ins_v, perm))


def all_transitions(digraph):
    """Yield every transition system (tuple of per-vertex dicts)."""
    ins, outs = in_out_arcs(digraph)
    per = [list(vertex_bijections(ins[v], outs[v]))
           for v in range(digraph[0])]
    yield from product(*per)


def transition_global(trans):
    """Flatten per-vertex dicts to one dict arc -> next arc."""
    g = {}
    for d in trans:
        g.update(d)
    return g


def transition_circuits(digraph, trans):
    """Directed circuits (lists of arc indices) of a transition system."""
    m = len(digraph[1])
    return perm_cycles(transition_global(trans), list(range(m)))


def transition_circuit_count(digraph, trans):
    return len(transition_circuits(digraph, trans))


def is_eulerian_transition(digraph, trans):
    return transition_circuit_count(digraph, trans) == 1


def eulerian_transitions(digraph):
    return [t for t in all_transitions(digraph)
            if is_eulerian_transition(digraph, t)]


def compatible(digraph, P, R):
    """True iff (P, R) comes from an alternating rotation system."""
    for pv, rv in zip(P, R):
        if not pv:
            continue
        rinv = {o: i for i, o in rv.items()}
        comp = {i: rinv[pv[i]] for i in pv}
        if perm_cycle_count(comp, list(pv)) != 1:
            return False
    return True


def defect(P, R):
    """S(P, R) = sum_v (cycles of R_v^{-1} P_v  - 1)."""
    total = 0
    for pv, rv in zip(P, R):
        if not pv:
            continue
        rinv = {o: i for i, o in rv.items()}
        comp = {i: rinv[pv[i]] for i in pv}
        total += perm_cycle_count(comp, list(pv)) - 1
    return total


def defect_profile(P, R):
    """Per-vertex cycle counts c_v(P, R)."""
    out = []
    for pv, rv in zip(P, R):
        if not pv:
            out.append(0)
            continue
        rinv = {o: i for i, o in rv.items()}
        comp = {i: rinv[pv[i]] for i in pv}
        out.append(perm_cycle_count(comp, list(pv)))
    return tuple(out)


# ----------------------------------------------------------------------
# Embeddings via transition pairs (oracle 2)
# ----------------------------------------------------------------------

def embeddings(digraph):
    """Yield (P, R, n_profaces, n_antifaces) for every directed
    embedding, enumerated through compatible transition pairs."""
    trans = list(all_transitions(digraph))
    counts = [transition_circuit_count(digraph, t) for t in trans]
    for i, P in enumerate(trans):
        for j, R in enumerate(trans):
            if compatible(digraph, P, R):
                yield P, R, counts[i], counts[j]


def face_distribution(digraph):
    """Counter of total face counts over all directed embeddings."""
    dist = Counter()
    for _P, _R, cp, cr in embeddings(digraph):
        dist[cp + cr] += 1
    return dist


def genus_of_faces(digraph, f):
    n, arcs = digraph
    num = 2 - n + len(arcs) - f
    if num % 2:
        raise ValueError("face count has wrong parity for Euler formula")
    return num // 2


def min_faces_bruteforce(digraph):
    """Min total faces over all directed embeddings, by enumeration
    of transition pairs (R candidates tried in increasing antiface
    count for each P, so the first compatible R is optimal for P)."""
    trans = list(all_transitions(digraph))
    counts = [transition_circuit_count(digraph, t) for t in trans]
    order = sorted(range(len(trans)), key=lambda i: counts[i])
    best = None
    for i, P in enumerate(trans):
        if best is not None and counts[i] + counts[order[0]] >= best:
            continue
        for j in order:
            if best is not None and counts[i] + counts[j] >= best:
                break
            if compatible(digraph, P, trans[j]):
                best = counts[i] + counts[j]
                break
    return best


def max_genus_bruteforce(digraph):
    return genus_of_faces(digraph, min_faces_bruteforce(digraph))


def genus_range(digraph):
    """Sorted list of genera realised by directed embeddings."""
    return sorted({genus_of_faces(digraph, f)
                   for f in face_distribution(digraph)})


# ----------------------------------------------------------------------
# Embeddings via alternating rotation systems (oracle 1, independent)
# ----------------------------------------------------------------------

def alternating_rotations(digraph):
    """Yield rotation systems: per vertex a cyclic list of arc-ends
    ('in', arc) / ('out', arc) alternating, with the first in-arc of
    each vertex fixed in position 0 to kill cyclic symmetry."""
    ins, outs = in_out_arcs(digraph)
    per_vertex = []
    for v in range(digraph[0]):
        opts = []
        if not ins[v]:
            per_vertex.append([()])
            continue
        first, rest_in = ins[v][0], ins[v][1:]
        for in_perm in permutations(rest_in):
            in_seq = (first,) + in_perm
            for out_perm in permutations(outs[v]):
                rot = []
                for a, b in zip(in_seq, out_perm):
                    rot.append(("in", a))
                    rot.append(("out", b))
                opts.append(tuple(rot))
        per_vertex.append(opts)
    yield from product(*per_vertex)


def rotation_face_counts(digraph, rotation):
    """Trace faces of a rotation system with darts.

    A dart is (arc, +1) traversed forward or (arc, -1) backward.
    At a vertex, the darts leaving v are ('out', a) forward darts and
    ('in', a) backward darts, in rotation order.  Face tracing:
    arrive along dart d, leave by the dart following reverse(d) in
    the rotation at the head vertex.
    """
    n, arcs = digraph
    # successor of each leaving dart-end in its vertex rotation
    succ = {}
    for v, rot in enumerate(rotation):
        for i, end in enumerate(rot):
            succ[(v, end)] = rot[(i + 1) % len(rot)]
    darts = [(a, s) for a in range(len(arcs)) for s in (+1, -1)]
    seen = set()
    faces = []
    for d in darts:
        if d in seen:
            continue
        face = []
        cur = d
        while cur not in seen:
            seen.add(cur)
            face.append(cur)
            a, s = cur
            head = arcs[a][1] if s == +1 else arcs[a][0]
            rev_end = ("in", a) if s == +1 else ("out", a)
            nxt_end = succ[(head, rev_end)]
            kind, b = nxt_end
            cur = (b, +1) if kind == "out" else (b, -1)
        faces.append(face)
    pro = sum(1 for f in faces if all(s == +1 for _a, s in f))
    anti = sum(1 for f in faces if all(s == -1 for _a, s in f))
    return pro, anti, faces


def rotation_face_distribution(digraph):
    dist = Counter()
    for rot in alternating_rotations(digraph):
        pro, anti, _ = rotation_face_counts(digraph, rot)
        dist[pro + anti] += 1
    return dist


def rotation_to_transitions(digraph, rotation):
    """Convert a rotation system to its (P, R) transition pair.

    P[a] = out-arc following in-arc a in the rotation (proface
    successor); R[a] = out-arc preceding in-arc a (antiface successor
    read forward).
    """
    P, R = [], []
    for rot in rotation:
        pv, rv = {}, {}
        L = len(rot)
        for i, (kind, a) in enumerate(rot):
            if kind == "in":
                pv[a] = rot[(i + 1) % L][1]
                rv[a] = rot[(i - 1) % L][1]
        P.append(pv)
        R.append(rv)
    return tuple(P), tuple(R)


# ----------------------------------------------------------------------
# The pair-of-Eulerian-circuits formula
# ----------------------------------------------------------------------

def min_defect(digraph):
    """min S(C, D) over pairs of Eulerian circuits; also a witness."""
    eul = eulerian_transitions(digraph)
    best = None
    witness = None
    for C in eul:
        for D in eul:
            s = defect(C, D)
            if best is None or s < best:
                best = s
                witness = (C, D)
    return best, witness


def min_faces_formula(digraph):
    s, _ = min_defect(digraph)
    return 2 + s


def max_genus_formula(digraph):
    n, arcs = digraph
    s, _ = min_defect(digraph)
    num = len(arcs) - n - s
    if num % 2:
        raise ValueError("defect parity mismatch")
    return num // 2


def is_upper_embeddable(digraph):
    """Maximum genus attains the Euler bound (2 or 3 faces)."""
    s, _ = min_defect(digraph)
    return s <= 1


def prescribed_clockwise_min_antifaces(digraph, P):
    """Fewest antifaces over embeddings with clockwise faces P.

    Formula: 1 + min_D S(P, D) over Eulerian circuits D.
    Returns (formula value, brute-force value)."""
    eul = eulerian_transitions(digraph)
    formula = 1 + min(defect(P, D) for D in eul)
    brute = min(transition_circuit_count(digraph, R)
                for R in all_transitions(digraph)
                if compatible(digraph, P, R))
    return formula, brute


# ----------------------------------------------------------------------
# Vertex amalgamation
# ----------------------------------------------------------------------

def amalgamate(d1, v1, d2, v2):
    """Identify vertex v1 of d1 with vertex v2 of d2."""
    n1, a1 = d1
    n2, a2 = d2
    # relabel d1 so v1 becomes 0; d2 vertices shift by n1-1, v2 -> 0
    map1 = {v1: 0}
    nxt = 1
    for v in range(n1):
        if v != v1:
            map1[v] = nxt
            nxt += 1
    map2 = {v2: 0}
    nxt = n1
    for v in range(n2):
        if v != v2:
            map2[v] = nxt
            nxt += 1
    arcs = [(map1[u], map1[v]) for u, v in a1]
    arcs += [(map2[u], map2[v]) for u, v in a2]
    return make_digraph(n1 + n2 - 1, arcs)


# ----------------------------------------------------------------------
# Counting Eulerian circuits: BEST theorem with exact determinant
# ----------------------------------------------------------------------

def bareiss_det(matrix):
    """Exact integer determinant (fraction-free Gaussian elimination)."""
    n = len(matrix)
    if n == 0:
        return 1
    a = [row[:] for row in matrix]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = None
            for i in range(k + 1, n):
                if a[i][k] != 0:
                    swap = i
                    break
            if swap is None:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // prev
        prev = a[k][k]
        for i in range(k + 1, n):
            a[i][k] = 0
    return sign * a[n - 1][n - 1]


def eulerian_circuit_count_best(digraph):
    """Number of Eulerian circuits with a fixed starting arc (BEST).

    ec(D) = t_w * prod_v (outdeg(v) - 1)! where t_w is the number of
    directed spanning trees rooted toward w (any vertex with arcs).
    Loops do not enter the tree count.
    """
    n, arcs = digraph
    ins, outs = in_out_arcs(digraph)
    verts = [v for v in range(n) if outs[v]]
    root = verts[0]
    others = [v for v in verts if v != root]
    idx = {v: i for i, v in enumerate(others)}
    # Laplacian minor: L[i][i] = indeg from others+root excluding loops,
    # L[i][j] = -#arcs j -> i.
    size = len(others)
    mat = [[0] * size for _ in range(size)]
    for u, v in arcs:
        if u == v:
            continue
        if v in idx:
            mat[idx[v]][idx[v]] += 1
            if u in idx:
                mat[idx[v]][idx[u]] -= 1
    trees = bareiss_det(mat) if size else 1
    prod = 1
    for v in verts:
        prod *= math.factorial(len(outs[v]) - 1)
    return trees * prod


# ----------------------------------------------------------------------
# Families
# ----------------------------------------------------------------------

def bouquet(k):
    """One vertex with k loops."""
    return make_digraph(1, [(0, 0)] * k)


def theta(k):
    """Two vertices, k arcs each way."""
    return make_digraph(2, [(0, 1)] * k + [(1, 0)] * k)


def bidirected_cycle(n):
    return make_digraph(n, [(i, (i + 1) % n) for i in range(n)]
                        + [(i, (i - 1) % n) for i in range(n)])


def directed_cycle_mult(n, k):
    """k parallel copies of the directed n-cycle."""
    return make_digraph(n, [(i, (i + 1) % n)
                            for _ in range(k) for i in range(n)])


def complete_bidirected(n):
    return make_digraph(n, [(i, j) for i in range(n)
                            for j in range(n) if i != j])


def complete_bipartite_bidirected(a, b):
    arcs = []
    for i in range(a):
        for j in range(b):
            arcs.append((i, a + j))
            arcs.append((a + j, i))
    return make_digraph(a + b, arcs)


def regular_tournament(n):
    if n % 2 == 0:
        raise ValueError("regular tournament needs odd n")
    k = (n - 1) // 2
    return make_digraph(n, [(i, (i + d) % n)
                            for i in range(n) for d in range(1, k + 1)])


def circulant(n, jumps):
    """Arcs i -> i+j for each jump j (indeg = outdeg = len(jumps))."""
    return make_digraph(n, [(i, (i + j) % n)
                            for i in range(n) for j in jumps])


def random_eulerian(n, m, rng):
    """Random Eulerian digraph from a random closed walk visiting
    every vertex: pick a random ordering of vertex visits."""
    if m < n:
        raise ValueError("need m >= n to visit every vertex")
    visits = list(range(n))
    rng.shuffle(visits)
    visits += [rng.randrange(n) for _ in range(m - n)]
    rng.shuffle(visits)
    arcs = [(visits[i], visits[(i + 1) % m]) for i in range(m)]
    return make_digraph(n, arcs)


def random_transition(digraph, rng):
    ins, outs = in_out_arcs(digraph)
    trans = []
    for v in range(digraph[0]):
        perm = outs[v][:]
        rng.shuffle(perm)
        trans.append(dict(zip(ins[v], perm)))
    return tuple(trans)


def random_eulerian_transition(digraph, rng, tries=10000):
    """Rejection-sample an Eulerian transition (small digraphs)."""
    for _ in range(tries):
        t = random_transition(digraph, rng)
        if is_eulerian_transition(digraph, t):
            return t
    raise RuntimeError("no Eulerian transition sampled")


# ----------------------------------------------------------------------
# Exhaustive small digraphs: all arc subsets (no loops) with
# indeg = outdeg = d at every vertex.
# ----------------------------------------------------------------------

def all_regular_digraphs(n, d, loops=False):
    possible = [(i, j) for i in range(n) for j in range(n)
                if loops or i != j]
    m = n * d
    # choose subsets via recursion with degree pruning
    chosen = []
    indeg = [0] * n
    outdeg = [0] * n

    def rec(idx):
        if len(chosen) == m:
            if all(indeg[v] == d and outdeg[v] == d for v in range(n)):
                yield make_digraph(n, list(chosen))
            return
        if idx == len(possible):
            return
        # prune: even taking everything left cannot reach m
        if len(chosen) + (len(possible) - idx) < m:
            return
        u, v = possible[idx]
        if outdeg[u] < d and indeg[v] < d:
            chosen.append((u, v))
            outdeg[u] += 1
            indeg[v] += 1
            yield from rec(idx + 1)
            chosen.pop()
            outdeg[u] -= 1
            indeg[v] -= 1
        yield from rec(idx + 1)

    yield from rec(0)


# ----------------------------------------------------------------------
# Heuristic search for larger digraphs: minimise the defect over pairs
# of Eulerian circuits by local swaps that preserve the Eulerian
# property, and minimise faces over embeddings directly.
# ----------------------------------------------------------------------

def swap_transition(trans, v, a, b):
    """Swap images of in-arcs a, b at vertex v; return new transition."""
    new = [dict(d) for d in trans]
    new[v][a], new[v][b] = new[v][b], new[v][a]
    return tuple(new)


def anneal_min_defect(digraph, rng, steps=20000, restarts=8):
    """Simulated annealing on S(C, D) over Eulerian circuit pairs.

    Moves swap two images in C or D at one vertex and are accepted
    only while both stay Eulerian circuits (checked exactly); this
    keeps the search inside the formula's feasible set.
    """
    ins, _outs = in_out_arcs(digraph)
    movable = [v for v in range(digraph[0]) if len(ins[v]) >= 2]
    best_overall = None
    for _ in range(restarts):
        C = random_eulerian_transition(digraph, rng)
        D = random_eulerian_transition(digraph, rng)
        cur = defect(C, D)
        best = cur
        for step in range(steps):
            if best == 0:
                break
            temp = max(0.02, 1.5 * (1 - step / steps))
            v = rng.choice(movable)
            a, b = rng.sample(ins[v], 2)
            if rng.random() < 0.5:
                C2 = swap_transition(C, v, a, b)
                if not is_eulerian_transition(digraph, C2):
                    continue
                new = defect(C2, D)
                if new <= cur or rng.random() < math.exp(-(new - cur) / temp):
                    C, cur = C2, new
            else:
                D2 = swap_transition(D, v, a, b)
                if not is_eulerian_transition(digraph, D2):
                    continue
                new = defect(C, D2)
                if new <= cur or rng.random() < math.exp(-(new - cur) / temp):
                    D, cur = D2, new
            best = min(best, cur)
        if best_overall is None or best < best_overall:
            best_overall = best
    return best_overall


# ----------------------------------------------------------------------
# Parity defect xi (the paper's invariant)
# ----------------------------------------------------------------------

def parity_defect(P, Q):
    """xi(P, Q) = #{v : c_v(P, Q) is even}, where c_v counts cycles of
    P_v^{-1} Q_v on I_v.  Equivalently sgn(P_v^{-1} Q_v) != (-1)^{d_v-1}.
    Vertices with d_v = 0 are not counted."""
    prof = defect_profile(Q, P)  # cycles of P^{-1} Q
    return sum(1 for c in prof if c and c % 2 == 0)


def parity_defect_vertices(P, Q):
    prof = defect_profile(Q, P)
    return tuple(v for v, c in enumerate(prof) if c and c % 2 == 0)


def xi_D(digraph):
    """xi_D = min xi(P, Q) over pairs of Eulerian circuits (Theorem 3:
    gamma_M = (beta - 1 - xi_D)/2, min faces = 2 + xi_D)."""
    eul = eulerian_transitions(digraph)
    best = None
    witness = None
    for P in eul:
        for Q in eul:
            x = parity_defect(P, Q)
            if best is None or x < best:
                best = x
                witness = (P, Q)
    return best, witness


def xi_of_P(digraph, P):
    """xi(P) = min_Q xi(P, Q) over Eulerian circuits Q."""
    eul = eulerian_transitions(digraph)
    return min(parity_defect(P, Q) for Q in eul)


def beta(digraph):
    n, arcs = digraph
    return len(arcs) - n + 1


def max_genus_theorem3(digraph):
    x, _ = xi_D(digraph)
    num = beta(digraph) - 1 - x
    if num % 2:
        raise ValueError("xi parity mismatch with beta")
    return num // 2


def hierholzer_transition(digraph, rng):
    """A uniformly-ish random Eulerian circuit transition via
    Hierholzer's algorithm with shuffled adjacency (always succeeds,
    unlike rejection sampling)."""
    n, arcs = digraph
    _ins, outs = in_out_arcs(digraph)
    adj = {v: outs[v][:] for v in range(n)}
    for v in range(n):
        rng.shuffle(adj[v])
    start = next(v for v in range(n) if outs[v])
    stack_v = [start]
    stack_a = []
    circuit = []
    while stack_v:
        v = stack_v[-1]
        if adj[v]:
            a = adj[v].pop()
            stack_v.append(arcs[a][1])
            stack_a.append(a)
        else:
            stack_v.pop()
            if stack_a:
                circuit.append(stack_a.pop())
    circuit.reverse()
    # transition: arc circuit[i] is followed by circuit[i+1]
    trans = [dict() for _ in range(n)]
    m = len(circuit)
    for i, a in enumerate(circuit):
        head = arcs[a][1]
        trans[head][a] = circuit[(i + 1) % m]
    return tuple(trans)


def anneal_min_xi(digraph, rng, steps=20000, restarts=8):
    """Simulated annealing on xi(P, Q) over Eulerian circuit pairs.

    Starts from Hierholzer circuits (first restart Q = P, which gives
    xi = number of even-degree vertices).  Moves swap two images or
    cyclically permute three images at one vertex of P or Q, accepted
    only while both sides stay Eulerian (checked exactly).  Returns
    the best xi found: an upper bound on xi_D, exact when it reaches
    the parity lower bound (beta - 1) mod 2."""
    ins, _outs = in_out_arcs(digraph)
    movable = [v for v in range(digraph[0]) if len(ins[v]) >= 2]
    best_overall = None
    for restart in range(restarts):
        P = hierholzer_transition(digraph, rng)
        Q = P if restart == 0 else hierholzer_transition(digraph, rng)
        cur = parity_defect(P, Q)
        best = cur
        for step in range(steps):
            if best <= (beta(digraph) - 1) % 2:
                break
            temp = max(0.02, 1.0 * (1 - step / steps))
            v = rng.choice(movable)
            if len(ins[v]) >= 3 and rng.random() < 0.5:
                a, b, c = rng.sample(ins[v], 3)

                def move(T, v=v, a=a, b=b, c=c):
                    new = [dict(d) for d in T]
                    new[v][a], new[v][b], new[v][c] = \
                        T[v][b], T[v][c], T[v][a]
                    return tuple(new)
            else:
                a, b = rng.sample(ins[v], 2)

                def move(T, v=v, a=a, b=b):
                    return swap_transition(T, v, a, b)
            if rng.random() < 0.5:
                P2 = move(P)
                if not is_eulerian_transition(digraph, P2):
                    continue
                new = parity_defect(P2, Q)
                if new <= cur or rng.random() < math.exp(-(new - cur) / temp):
                    P, cur = P2, new
            else:
                Q2 = move(Q)
                if not is_eulerian_transition(digraph, Q2):
                    continue
                new = parity_defect(P, Q2)
                if new <= cur or rng.random() < math.exp(-(new - cur) / temp):
                    Q, cur = Q2, new
            best = min(best, cur)
        if best_overall is None or best < best_overall:
            best_overall = best
    return best_overall


def transition_signs(digraph, trans):
    """Per-vertex signs s_v(P) in {+1,-1} (0 if d_v=0), where P_v is
    read as a permutation I_v -> O_v in the listed orders.  Then
    sgn(P_v^{-1} Q_v) = s_v(P) s_v(Q), and v is a defect vertex of
    (P, Q) iff s_v(P) s_v(Q) = (-1)^{d_v}."""
    ins, outs = in_out_arcs(digraph)
    signs = []
    for v in range(digraph[0]):
        if not ins[v]:
            signs.append(0)
            continue
        pos = {a: i for i, a in enumerate(outs[v])}
        pi = [pos[trans[v][a]] for a in ins[v]]
        inv = sum(1 for i in range(len(pi)) for j in range(i + 1, len(pi))
                  if pi[i] > pi[j])
        signs.append(-1 if inv % 2 else 1)
    return tuple(signs)


def xi_D_fast(digraph):
    """xi_D via sign vectors: only <= 2^n distinct sign patterns can
    occur, so pair enumeration over patterns (with one representative
    transition each) replaces pair enumeration over all Eulerian
    circuits.  Returns (xi_D, (P, Q) witness, #Eulerian transitions,
    #distinct sign patterns)."""
    ins, _outs = in_out_arcs(digraph)
    target = tuple((-1) ** len(ins[v]) if ins[v] else 0
                   for v in range(digraph[0]))
    reps = {}
    eul = eulerian_transitions(digraph)
    for P in eul:
        reps.setdefault(transition_signs(digraph, P), P)
    patterns = list(reps)
    best = None
    witness = None
    for a in patterns:
        for b in patterns:
            x = sum(1 for v in range(digraph[0])
                    if target[v] and a[v] * b[v] == target[v])
            if best is None or x < best:
                best = x
                witness = (reps[a], reps[b])
    return best, witness, len(eul), len(patterns)
