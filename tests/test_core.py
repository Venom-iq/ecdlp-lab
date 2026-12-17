import itertools, random
import numpy as np
import pytest
from ecdlp_lab import Curve, make_curve, brute, bsgs, rho, sat_solve, shor_sim, is_prime

P256 = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
N256 = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
G256 = (0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
        0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8)


@pytest.fixture(scope="module")
def curve():
    random.seed(1)
    return make_curve(14)


def test_group_order_and_inverse(curve):
    E = curve
    assert E.mul(E.n) is None
    assert E.mul(E.n - 1) == E.neg(E.G)


def test_add_commutes_and_associates(curve):
    E = curve; random.seed(2)
    A, B, C = (E.mul(random.randrange(1, E.n)) for _ in range(3))
    assert E.add(A, B) == E.add(B, A)
    assert E.add(E.add(A, B), C) == E.add(A, E.add(B, C))


@pytest.mark.parametrize("solver", [brute, bsgs, rho])
def test_generic_solvers(curve, solver):
    E = curve; random.seed(3)
    for _ in range(3):
        k = random.randrange(1, E.n)
        assert solver(E, E.mul(k)) == k


def test_secp256k1_constants():
    E = Curve(P256, G256, N256)
    assert is_prime(N256) and is_prime(P256)
    assert (G256[1] ** 2 - G256[0] ** 3 - 7) % P256 == 0
    assert E.mul(N256) is None


def test_sat_small_curve():
    random.seed(4)
    E = make_curve(6); k = random.randrange(1, E.n)
    r = sat_solve(E, E.mul(k), 30000)
    assert r is not None and r % E.n == k


def test_shor_simulation():
    random.seed(5); np.random.seed(5)
    E = make_curve(6); k = random.randrange(1, E.n)
    assert shor_sim(E, E.mul(k)) == k
