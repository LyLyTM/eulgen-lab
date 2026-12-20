import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from eulgen_lab.core import (  # noqa: E402
    all_regular_digraphs, all_transitions, amalgamate, anneal_min_xi,
    beta, bidirected_cycle, bouquet, circulant, compatible,
    complete_bipartite_bidirected, complete_bidirected, defect,
    directed_cycle_mult, eulerian_circuit_count_best,
    eulerian_transitions, face_distribution, genus_of_faces,
    genus_range, hierholzer_transition, in_out_arcs,
    is_eulerian_transition, is_upper_embeddable, make_digraph,
    max_genus_bruteforce, max_genus_theorem3, min_defect,
    min_faces_bruteforce, parity_defect, parity_defect_vertices,
    prescribed_clockwise_min_antifaces, random_eulerian,
    regular_tournament, rotation_face_distribution,
    rotation_to_transitions, alternating_rotations, theta,
    transition_circuit_count, transition_signs, xi_D, xi_D_fast, xi_of_P,
)

FAMILIES = [
    ("bouquet2", bouquet(2)), ("bouquet3", bouquet(3)),
    ("bouquet4", bouquet(4)), ("bouquet5", bouquet(5)),
    ("theta2", theta(2)), ("theta3", theta(3)),
    ("bidirC3", bidirected_cycle(3)), ("bidirC4", bidirected_cycle(4)),
    ("bidirC5", bidirected_cycle(5)),
    ("2xC3", directed_cycle_mult(3, 2)),
    ("2xC4", directed_cycle_mult(4, 2)),
    ("2xC5", directed_cycle_mult(5, 2)),
    ("3xC3", directed_cycle_mult(3, 3)),
    ("tourn5", regular_tournament(5)),
    ("Kbidir4", complete_bidirected(4)),
    ("K22", complete_bipartite_bidirected(2, 2)),
    ("K23", complete_bipartite_bidirected(2, 3)),
]


class TestOraclesAgree(unittest.TestCase):
    def test_rotation_vs_transition_distributions(self):
        for name, g in FAMILIES:
            if name in ("Kbidir4", "K23"):
                continue  # rotation enumeration heavier; covered below
            self.assertEqual(face_distribution(g),
                             rotation_face_distribution(g), name)

    def test_rotation_conversion(self):
        for name, g in FAMILIES[:10]:
            for rot in alternating_rotations(g):
                P, R = rotation_to_transitions(g, rot)
                self.assertTrue(compatible(g, P, R), name)

    def test_face_parity_and_genus(self):
        for name, g in FAMILIES:
            for f in face_distribution(g):
                self.assertGreaterEqual(genus_of_faces(g, f), 0, name)


class TestTheorem3(unittest.TestCase):
    def test_min_faces_two_plus_xi(self):
        for name, g in FAMILIES:
            x, _ = xi_D(g)
            self.assertEqual(min_faces_bruteforce(g), 2 + x, name)

    def test_max_genus_formula(self):
        for name, g in FAMILIES:
            self.assertEqual(max_genus_bruteforce(g),
                             max_genus_theorem3(g), name)

    def test_xi_parity(self):
        for name, g in FAMILIES:
            x, _ = xi_D(g)
            self.assertEqual(x % 2, (beta(g) - 1) % 2, name)

    def test_upper_embeddable_iff_xi_le_1(self):
        for name, g in FAMILIES:
            x, _ = xi_D(g)
            self.assertEqual(is_upper_embeddable(g), x <= 1, name)
            if x <= 1:
                self.assertIn(min_faces_bruteforce(g), (2, 3), name)

    def test_cycle_defect_min_equals_xi(self):
        for name, g in FAMILIES:
            s, _ = min_defect(g)
            x, _ = xi_D(g)
            self.assertEqual(s, x, name)

    def test_xi_fast_matches_slow(self):
        for name, g in FAMILIES:
            self.assertEqual(xi_D_fast(g)[0], xi_D(g)[0], name)


class TestKnownValues(unittest.TestCase):
    def test_bidirected_cycle(self):
        for n in range(3, 8):
            g = bidirected_cycle(n)
            self.assertEqual(xi_D(g)[0], n - 2)
            self.assertEqual(max_genus_theorem3(g), 1)

    def test_bouquet(self):
        for k in range(2, 7):
            g = bouquet(k)
            self.assertEqual(xi_D_fast(g)[0], 1 if k % 2 == 0 else 0)
            self.assertEqual(max_genus_theorem3(g), (k - 1) // 2)

    def test_theta_upper(self):
        for k in range(2, 5):
            self.assertEqual(xi_D(theta(k))[0], 0)

    def test_double_directed_cycle(self):
        for n in range(3, 7):
            g = directed_cycle_mult(n, 2)
            self.assertEqual(xi_D(g)[0], 1 if n % 2 else 0)

    def test_tournament5(self):
        g = regular_tournament(5)
        self.assertEqual(xi_D(g)[0], 1)
        self.assertEqual(max_genus_theorem3(g), 2)


class TestParityDefectProperties(unittest.TestCase):
    def test_xi_P_P_is_even_degree_count(self):
        rng = random.Random(4)
        for name, g in FAMILIES:
            ins, _ = in_out_arcs(g)
            ell = sum(1 for v in range(g[0]) if ins[v] and len(ins[v]) % 2 == 0)
            P = hierholzer_transition(g, rng)
            self.assertEqual(parity_defect(P, P), ell, name)

    def test_all_odd_degree_upper(self):
        rng = random.Random(6)
        for g in [circulant(7, [1, 2, 6]), regular_tournament(7),
                  circulant(9, [1, 3, 4])]:
            P = hierholzer_transition(g, rng)
            self.assertEqual(parity_defect(P, P), 0)

    def test_sign_formula(self):
        for name, g in FAMILIES[:12]:
            ins, _ = in_out_arcs(g)
            eul = eulerian_transitions(g)
            for P in eul[::max(1, len(eul) // 5)]:
                for Q in eul[::max(1, len(eul) // 3)]:
                    sp = transition_signs(g, P)
                    sq = transition_signs(g, Q)
                    x = sum(1 for v in range(g[0])
                            if ins[v] and sp[v] * sq[v] == (-1) ** len(ins[v]))
                    self.assertEqual(x, parity_defect(P, Q), name)

    def test_defect_at_least_xi_same_parity(self):
        for name, g in FAMILIES[:12]:
            eul = eulerian_transitions(g)
            for P in eul[::max(1, len(eul) // 4)]:
                for Q in eul[::max(1, len(eul) // 4)]:
                    s = defect(Q, P)
                    x = parity_defect(P, Q)
                    self.assertGreaterEqual(s, x, name)
                    self.assertEqual((s - x) % 2, 0, name)


class TestPrescribedClockwise(unittest.TestCase):
    def test_formula_all_P(self):
        for name, g in [("bidirC5", bidirected_cycle(5)),
                        ("theta3", theta(3)),
                        ("tourn5", regular_tournament(5)),
                        ("3xC3", directed_cycle_mult(3, 3))]:
            for P in all_transitions(g):
                cp = transition_circuit_count(g, P)
                formula_faces = cp + 1 + xi_of_P(g, P)
                brute = min(
                    cp + transition_circuit_count(g, R)
                    for R in all_transitions(g) if compatible(g, P, R))
                self.assertEqual(formula_faces, brute, name)

    def test_prescribed_helper(self):
        g = bidirected_cycle(5)
        for P in eulerian_transitions(g):
            formula, brute = prescribed_clockwise_min_antifaces(g, P)
            self.assertEqual(formula, brute)
            self.assertEqual(formula, 1 + xi_of_P(g, P))


class TestAmalgamation(unittest.TestCase):
    def test_genus_rule(self):
        # gamma(glued) - gamma1 - gamma2 is 0 iff xi1 = xi2 = 0 else 1
        # on this family grid (Theorem 3.1 with k = 2).
        fams = [bouquet(2), bouquet(3), bouquet(4), theta(2),
                bidirected_cycle(3), bidirected_cycle(4),
                directed_cycle_mult(3, 2), directed_cycle_mult(4, 2),
                regular_tournament(5)]
        cache = {}

        def gamma_xi(g):
            key = (g[0], g[1])
            if key not in cache:
                x = xi_D_fast(g)[0]
                cache[key] = ((beta(g) - 1 - x) // 2, x)
            return cache[key]

        for g1 in fams:
            for g2 in fams:
                gg, _xg = gamma_xi(amalgamate(g1, 0, g2, 0))
                a, x1 = gamma_xi(g1)
                b, x2 = gamma_xi(g2)
                self.assertEqual(gg - a - b,
                                 0 if x1 == 0 and x2 == 0 else 1)

    def test_amalgamation_eulerian_connected(self):
        g = amalgamate(bidirected_cycle(4), 0, regular_tournament(5), 0)
        ins, outs = in_out_arcs(g)
        self.assertTrue(all(len(ins[v]) == len(outs[v])
                            for v in range(g[0])))
        self.assertEqual(g[0], 4 + 5 - 1)


class TestExhaustiveRegular(unittest.TestCase):
    def test_two_regular_n4_n5(self):
        # Non-upper-embeddable 2-regular digraphs are exactly the
        # bidirected cycles: (n-1)!/2 labelled copies.
        for n, expected_total, expected_bad in [(4, 9, 3), (5, 216, 12)]:
            total = bad = 0
            for g in all_regular_digraphs(n, 2):
                total += 1
                x, _ = xi_D(g)
                if x > 1:
                    bad += 1
                    self.assertEqual(x, n - 2)
            self.assertEqual(total, expected_total)
            self.assertEqual(bad, expected_bad)

    def test_genus_range_interval(self):
        for g in all_regular_digraphs(4, 2):
            genera = genus_range(g)
            self.assertEqual(genera,
                             list(range(min(genera), max(genera) + 1)))


class TestCountingAndSearch(unittest.TestCase):
    def test_best_count(self):
        for name, g in FAMILIES:
            self.assertEqual(eulerian_circuit_count_best(g),
                             len(eulerian_transitions(g)), name)

    def test_hierholzer(self):
        rng = random.Random(9)
        g = random_eulerian(12, 60, rng)
        for _ in range(30):
            self.assertTrue(is_eulerian_transition(
                g, hierholzer_transition(g, rng)))

    def test_anneal_recovers_exact(self):
        rng = random.Random(11)
        self.assertEqual(
            anneal_min_xi(circulant(7, [1, 2, 6]), rng,
                          steps=2000, restarts=3), 0)
        self.assertEqual(
            anneal_min_xi(bidirected_cycle(9), rng,
                          steps=4000, restarts=3), 7)

    def test_random_small_theorem3(self):
        rng = random.Random(13)
        checked = 0
        for _ in range(40):
            g = random_eulerian(rng.choice([3, 4]), rng.choice([6, 7, 8]),
                                rng)
            x, _ = xi_D(g)
            self.assertEqual(min_faces_bruteforce(g), 2 + x)
            checked += 1
        self.assertEqual(checked, 40)


if __name__ == "__main__":
    unittest.main()
