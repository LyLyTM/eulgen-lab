"""Benchmark: 15 tables for eulgen-lab (arXiv:2612.27829)."""
import random
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from eulgen_lab.core import (  # noqa: E402
    all_regular_digraphs, all_transitions, amalgamate, anneal_min_xi,
    beta, bidirected_cycle, bouquet, circulant, compatible,
    complete_bipartite_bidirected, complete_bidirected, defect,
    directed_cycle_mult, eulerian_circuit_count_best,
    eulerian_transitions, face_distribution, genus_of_faces,
    hierholzer_transition, in_out_arcs, is_connected,
    max_genus_theorem3, min_defect, min_faces_bruteforce, parity_defect,
    random_eulerian, regular_tournament, rotation_face_distribution,
    theta, transition_circuit_count, xi_D, xi_D_fast, xi_of_P,
)

FAMILIES = [
    ("bouquet3", bouquet(3)), ("bouquet4", bouquet(4)),
    ("bouquet5", bouquet(5)), ("theta3", theta(3)),
    ("bidirC4", bidirected_cycle(4)), ("bidirC5", bidirected_cycle(5)),
    ("bidirC6", bidirected_cycle(6)),
    ("2xC4", directed_cycle_mult(4, 2)),
    ("2xC5", directed_cycle_mult(5, 2)),
    ("3xC3", directed_cycle_mult(3, 3)),
    ("tourn5", regular_tournament(5)),
    ("Kbidir4", complete_bidirected(4)),
    ("K23bidir", complete_bipartite_bidirected(2, 3)),
]


def gamma_xi(g, cache={}):
    key = (g[0], g[1])
    if key not in cache:
        x = xi_D_fast(g)[0]
        cache[key] = ((beta(g) - 1 - x) // 2, x)
    return cache[key]


def main():
    t0 = time.time()

    print("== 1. Theorem 3 on families: min faces = 2 + xi_D ==")
    print("family n m beta #eul xi_D min_faces_brute gamma_M upper")
    for name, g in FAMILIES:
        x, _w, neul, _np = xi_D_fast(g)
        print(name, g[0], len(g[1]), beta(g), neul, x,
              min_faces_bruteforce(g), gamma_xi(g)[0], x <= 1)

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 2. Two oracles: rotation systems vs transition pairs ==")
    for name, g in FAMILIES[:11]:
        fd = face_distribution(g)
        rd = rotation_face_distribution(g)
        print(name, "embeddings", sum(fd.values()),
              "face_dist", dict(sorted(fd.items())), "agree", fd == rd)

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 3. Bidirected cycles: xi = n-2, gamma_M = 1 always ==")
    for n in range(3, 10):
        g = bidirected_cycle(n)
        print(n, "beta", beta(g), "xi", xi_D_fast(g)[0],
              "gamma", gamma_xi(g)[0],
              "upper_bound_gamma", (beta(g) - 1) // 2)

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 4. Bouquets and thetas ==")
    for k in range(2, 9):
        g = bouquet(k)
        print("bouquet", k, "xi", xi_D_fast(g)[0],
              "gamma", gamma_xi(g)[0],
              "#eul", eulerian_circuit_count_best(g))
    for k in range(2, 6):
        g = theta(k)
        print("theta", k, "xi", xi_D_fast(g)[0],
              "gamma", gamma_xi(g)[0],
              "#eul", eulerian_circuit_count_best(g))

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 5. All 2-regular digraphs n=3,4,5,6 (no loops) ==")
    for n in (3, 4, 5, 6):
        total = conn = 0
        xdist = Counter()
        for g in all_regular_digraphs(n, 2):
            total += 1
            if not is_connected(g):
                continue
            conn += 1
            xdist[xi_D(g)[0]] += 1
        print("n", n, "total", total, "connected", conn,
              "xi_dist", dict(sorted(xdist.items())),
              "xi=n-2 (bidirected cycles)", xdist.get(n - 2, 0)
              if n > 3 else xdist.get(1, 0))

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 6. Genus range is an interval (Duke analogue) ==")
    for name, g in FAMILIES[:11]:
        genera = sorted({genus_of_faces(g, f)
                         for f in face_distribution(g)})
        print(name, "genera", genera,
              "interval", genera == list(range(min(genera),
                                                max(genera) + 1)))

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 7. Cycle defect S vs parity defect xi (same minimum) ==")
    for name, g in FAMILIES:
        s, _ = min_defect(g)
        x, _ = xi_D(g)
        eul = eulerian_transitions(g)
        gaps = Counter()
        for P in eul[::max(1, len(eul) // 6)]:
            for Q in eul[::max(1, len(eul) // 6)]:
                gaps[defect(Q, P) - parity_defect(P, Q)] += 1
        print(name, "min S", s, "xi_D", x,
              "sampled S-xi gaps", dict(sorted(gaps.items())))

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 8. xi(P,P) = #even-degree vertices; all-odd => xi_D = 0 ==")
    rng = random.Random(4)
    for name, g in FAMILIES:
        ins, _ = in_out_arcs(g)
        ell = sum(1 for v in range(g[0])
                  if ins[v] and len(ins[v]) % 2 == 0)
        P = hierholzer_transition(g, rng)
        print(name, "ell", ell, "xi(P,P)", parity_defect(P, P),
              "xi_D", xi_D_fast(g)[0])

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 9. Prescribed clockwise faces (Corollary 2.3), all P ==")
    for name, g in [("bidirC5", bidirected_cycle(5)),
                    ("theta3", theta(3)),
                    ("tourn5", regular_tournament(5)),
                    ("3xC3", directed_cycle_mult(3, 3))]:
        bad = 0
        worst = 0
        for P in all_transitions(g):
            cp = transition_circuit_count(g, P)
            formula = cp + 1 + xi_of_P(g, P)
            brute = min(cp + transition_circuit_count(g, R)
                        for R in all_transitions(g)
                        if compatible(g, P, R))
            bad += formula != brute
            worst = max(worst, formula)
        print(name, "#P", sum(1 for _ in all_transitions(g)),
              "violations", bad, "max prescribed min faces", worst,
              "unprescribed", 2 + xi_D_fast(g)[0])

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 10. Vertex amalgamation (Theorem 3.1, k=2) ==")
    fams = [("bouquet2", bouquet(2)), ("bouquet3", bouquet(3)),
            ("bouquet4", bouquet(4)), ("theta2", theta(2)),
            ("bidirC3", bidirected_cycle(3)),
            ("bidirC4", bidirected_cycle(4)),
            ("2xC3", directed_cycle_mult(3, 2)),
            ("2xC4", directed_cycle_mult(4, 2)),
            ("tourn5", regular_tournament(5))]
    dg_dist = Counter()
    bad = 0
    for _n1, g1 in fams:
        for _n2, g2 in fams:
            gg, _xg = gamma_xi(amalgamate(g1, 0, g2, 0))
            a, x1 = gamma_xi(g1)
            b, x2 = gamma_xi(g2)
            dg = gg - a - b
            dg_dist[dg] += 1
            bad += dg != (0 if x1 == 0 and x2 == 0 else 1)
    print("pairs", len(fams) ** 2, "dgamma_dist",
          dict(sorted(dg_dist.items())),
          "rule '0 iff xi1=xi2=0 else 1' violations", bad)

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 11. Sign patterns: xi_D from <= 2^n patterns ==")
    for name, g in FAMILIES + [("bouquet8", bouquet(8)),
                               ("theta5", theta(5))]:
        x, _w, neul, npat = xi_D_fast(g)
        print(name, "n", g[0], "#eul_transitions", neul,
              "#sign_patterns", npat, "2^n", 2 ** g[0], "xi", x)

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 12. BEST theorem vs enumerated Eulerian transitions ==")
    for name, g in FAMILIES:
        print(name, "BEST", eulerian_circuit_count_best(g),
              "enumerated", len(eulerian_transitions(g)))

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 13. Random small digraphs: Theorem 3 brute-force check ==")
    rng = random.Random(13)
    checked = upper = 0
    xdist = Counter()
    for _ in range(300):
        g = random_eulerian(rng.choice([3, 4, 5]),
                            rng.choice([6, 7, 8, 9]), rng)
        x, _ = xi_D(g)
        assert min_faces_bruteforce(g) == 2 + x
        checked += 1
        upper += x <= 1
        xdist[x] += 1
    print("checked", checked, "upper", upper,
          "xi_dist", dict(sorted(xdist.items())))

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 14. Annealing xi on larger digraphs (upper bounds) ==")
    rng = random.Random(21)
    for name, g in [("circulant7[1,2,6]", circulant(7, [1, 2, 6])),
                    ("tourn7", regular_tournament(7)),
                    ("bidirC9", bidirected_cycle(9)),
                    ("circulant11[1,3,4]", circulant(11, [1, 3, 4]))]:
        ins, _ = in_out_arcs(g)
        ell = sum(1 for v in range(g[0])
                  if ins[v] and len(ins[v]) % 2 == 0)
        est = anneal_min_xi(g, rng, steps=6000, restarts=4)
        print(name, "beta", beta(g), "ell", ell, "anneal xi<=", est,
              "parity_lb", (beta(g) - 1) % 2)
    for n, m in [(16, 48), (24, 72)]:
        for _ in range(2):
            g = random_eulerian(n, m, rng)
            ins, _ = in_out_arcs(g)
            ell = sum(1 for v in range(n)
                      if ins[v] and len(ins[v]) % 2 == 0)
            est = anneal_min_xi(g, rng, steps=16000, restarts=6)
            print(f"random n={n} m={m}", "beta", beta(g), "ell", ell,
                  "anneal xi<=", est, "parity_lb", (beta(g) - 1) % 2)

    print(f"[{time.time()-t0:.1f}s]")
    print("\n== 15. How far from upper-embeddable? xi_D / beta ==")
    for name, g in FAMILIES:
        x = xi_D_fast(g)[0]
        print(name, "xi", x, "beta", beta(g),
              "xi/beta", round(x / beta(g), 3),
              "gamma", gamma_xi(g)[0],
              "euler_bound", (beta(g) - 1) // 2)

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
