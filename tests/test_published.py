import itertools, random
import numpy as np
import pytest
from ecdlp_lab import make_curve
from ecdlp_pohlig import weak_curve, solve, ph, factor_order
from ecdlp_published import s3_coeffs, IndexCalculus, minors_attack
from ecdlp_detect import mitm_count


def test_pohlig_hellman_on_weak_curve():
    rng = random.Random(11); random.seed(11)
    p, fac = weak_curve(48, rng)
    E = solve(p, fac); fo = factor_order(E.n, fac)
    k = random.randrange(1, E.n)
    assert ph(E, E.mul(k), fo) == k


def test_semaev_s3_vanishes_on_real_sums():
    random.seed(6); E = make_curve(12); p = E.p
    checked = 0
    for _ in range(100):
        P1 = E.mul(random.randrange(1, E.n)); P2 = E.mul(random.randrange(1, E.n))
        if P1[0] == P2[0]: continue
        R = E.add(P1, P2)
        A, B, C = s3_coeffs(P1[0], R[0], p)
        assert (A * P2[0] ** 2 + B * P2[0] + C) % p == 0
        checked += 1
    assert checked > 50


def test_index_calculus_recovers_k():
    random.seed(7); E = make_curve(12)
    k = random.randrange(2, E.n); Q = E.mul(k)
    ic = IndexCalculus(E, int(2.5 * E.p ** 0.5))
    kk, _, _ = ic.run(Q)
    assert kk == k


def test_minors_attack_recovers_k():
    random.seed(8); E = make_curve(12)
    k = random.randrange(2, E.n); E.Q = E.mul(k)
    m, _ = minors_attack(E, 4, True, 3000)
    assert m == k


def test_mitm_count_matches_brute_force():
    rng = random.Random(9); n = 101; kk = 6
    vals = np.array([rng.randrange(n) for _ in range(2 * kk)], dtype=np.int64)
    brute = sum(1 for c in itertools.combinations(range(2 * kk), kk) if sum(vals[list(c)]) % n == 0)
    assert mitm_count(vals, kk, n) == brute
