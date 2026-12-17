#!/usr/bin/env python3
"""
ECDLP Lab - تجربة كل الطرق على منحنيات y^2 = x^3 + 7 (mod p) بأحجام صغيرة.
الطرق: brute force, BSGS, Pollard rho, اختزال لـ SAT/SMT (z3), محاكاة Shor.
"""
import random, time, sys
from math import isqrt, gcd
import numpy as np

# ---------------------------------------------------------------- منحنى
class Curve:
    def __init__(self, p, G, n):
        self.p, self.G, self.n, self.a, self.b = p, G, n, 0, 7

    def add(self, P, Q):
        p = self.p
        if P is None: return Q
        if Q is None: return P
        (x1, y1), (x2, y2) = P, Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if P == Q:
            m = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
        else:
            m = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (m * m - x1 - x2) % p
        return (x3, (m * (x1 - x3) - y1) % p)

    def neg(self, P):
        return None if P is None else (P[0], (-P[1]) % self.p)

    def mul(self, k, P=None):
        P = P or self.G
        R = None
        while k:
            if k & 1: R = self.add(R, P)
            P = self.add(P, P)
            k >>= 1
        return R


def is_prime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True


def count_points(p):
    """عدد نقاط y^2=x^3+7 بطريقة Euler criterion (يشتغل لحد p~ 10^6 بوقت معقول)."""
    cnt = 1
    e = (p - 1) // 2
    for x in range(p):
        r = (x * x * x + 7) % p
        if r == 0: cnt += 1
        elif pow(r, e, p) == 1: cnt += 2
    return cnt


def sqrt_mod(a, p):
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt * tt % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def make_curve(bits, rng=random):
    """يلاقي p بحجم bits بحيث رتبة المنحنى n أولية (مثل secp256k1)."""
    p = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
    while True:
        if is_prime(p):
            N = count_points(p) if bits <= 22 else None
            if N is not None and is_prime(N) and N != p:
                # أي نقطة غير لانهاية رتبتها N
                while True:
                    x = rng.randrange(p)
                    r = (x ** 3 + 7) % p
                    if r and pow(r, (p - 1) // 2, p) == 1:
                        return Curve(p, (x, sqrt_mod(r, p)), N)
        p += 2


# ---------------------------------------------------------------- 1) brute force
def brute(E, Q):
    R = None
    for k in range(E.n):
        if R == Q: return k
        R = E.add(R, E.G)


# ---------------------------------------------------------------- 2) BSGS
def bsgs(E, Q, bound=None):
    bound = bound or E.n
    m = isqrt(bound) + 1
    table, R = {}, None
    for j in range(m):
        table.setdefault(R, j)
        R = E.add(R, E.G)
    step = E.neg(E.mul(m))
    S = Q
    for i in range(m + 1):
        if S in table: return (i * m + table[S]) % E.n
        S = E.add(S, step)


# ---------------------------------------------------------------- 3) Pollard rho
def rho(E, Q, tries=20):
    n, G = E.n, E.G
    for _ in range(tries):
        def step(R, a, b):
            s = R[0] % 3 if R else 0
            if s == 0: return E.add(R, G), (a + 1) % n, b
            if s == 1: return E.add(R, Q), a, (b + 1) % n
            return E.add(R, R), 2 * a % n, 2 * b % n
        a0, b0 = random.randrange(n), random.randrange(n)
        R0 = E.add(E.mul(a0), E.mul(b0, Q))
        X, a, b = R0, a0, b0
        Y, c, d = R0, a0, b0
        for _ in range(8 * isqrt(n) + 100):
            X, a, b = step(X, a, b)
            Y, c, d = step(*step(Y, c, d)[:3])
            if X == Y: break
        else:
            continue
        db = (b - d) % n
        if db == 0: continue
        k = (c - a) * pow(db, -1, n) % n
        if E.mul(k) == Q: return k
    return None


# ---------------------------------------------------------------- 4) SAT / SMT (z3)
def sat_solve(E, Q, timeout_ms=60000, build_only=False):
    """
    الاختزال: Q = sum(b_i * 2^i G)، المجاهيل هي البتات b_i (و inverse لكل جمع).
    كل عملية modular تترجم لـ bit-vectors ثم z3 يحولها CNF ويستخدم SAT solver.
    مضاعفات 2^i G ثوابت علنية.
    """
    import z3
    p, n = E.p, E.n
    nb = n.bit_length()
    W = 2 * p.bit_length() + 3
    bv = lambda v: z3.BitVecVal(v, W)
    P_ = bv(p)
    bits = [z3.Bool(f"b{i}") for i in range(nb)]
    pw, P = [], E.G
    for i in range(nb):
        pw.append(P); P = E.add(P, P)
    s = z3.Solver(); s.set("timeout", timeout_ms)
    cnt = [0]

    def fresh(name):
        cnt[0] += 1
        return z3.BitVec(f"{name}{cnt[0]}", W)

    def zadd(A, B):
        ia, xa, ya = A
        ib, xb, yb = B
        cnt[0] += 1
        inf = z3.Bool(f"inf{cnt[0]}")
        x3, y3, m, inv = fresh("x"), fresh("y"), fresh("m"), fresh("v")
        dx = z3.URem(xb + P_ - xa, P_)
        opp = z3.And(dx == 0, z3.URem(ya + yb, P_) == 0)
        gen = z3.And(z3.Not(ia), z3.Not(ib), z3.Not(opp))
        s.add(z3.Implies(gen, z3.And(
            z3.ULT(inv, P_), z3.URem(dx * inv, P_) == 1,
            m == z3.URem((yb + P_ - ya) * inv, P_),
            x3 == z3.URem(m * m + 2 * P_ - xa - xb, P_),
            y3 == z3.URem(m * (xa + P_ - x3) + P_ - ya, P_),
            z3.Not(inf))))
        s.add(z3.Implies(ia, z3.And(inf == ib, x3 == xb, y3 == yb)))
        s.add(z3.Implies(z3.And(z3.Not(ia), ib), z3.And(z3.Not(inf), x3 == xa, y3 == ya)))
        s.add(z3.Implies(z3.And(z3.Not(ia), z3.Not(ib), opp), z3.And(inf, x3 == 0, y3 == 0)))
        # حالة المضاعفة A==B مستحيلة هنا: مجموع القوى الأقل < 2^i < n
        s.add(z3.Not(z3.And(z3.Not(ia), z3.Not(ib), dx == 0, z3.Not(opp))))
        return (inf, x3, y3)

    acc = (z3.BoolVal(True), bv(0), bv(0))
    for i in range(nb):
        new = zadd(acc, (z3.BoolVal(False), bv(pw[i][0]), bv(pw[i][1])))
        acc = tuple(z3.If(bits[i], a, b) for a, b in zip(new, acc))
    s.add(z3.Not(acc[0]), acc[1] == bv(Q[0]), acc[2] == bv(Q[1]))
    if build_only: return s
    if s.check() != z3.sat: return None
    m = s.model()
    return sum(1 << i for i in range(nb) if z3.is_true(m.eval(bits[i], model_completion=True)))


# ---------------------------------------------------------------- 5) محاكاة Shor
def shor_sim(E, Q, shots=20):
    """
    محاكاة كلاسيكية لـ Shor على مجموعة برتبة n (يحتاج ذاكرة n^2 !):
    الحالة بعد القياس: تراكب منتظم على (a,b) بحيث aG+bQ = R. QFT ثنائية → قمم عند d = k*c (mod n).
    محاكاة فقط: ما فيها تسريع، تبين المنطق الرياضي الذي يستغله الحاسوب الكمّي.
    """
    n = E.n
    assert n < 400, "المحاكاة تحتاج n^2 ذاكرة؛ استخدم n صغير"
    mult = [E.mul(i) for i in range(n)]
    bQ = [E.mul(b, Q) for b in range(n)]
    for _ in range(shots):
        a0, b0 = random.randrange(n), random.randrange(n)
        R = E.add(mult[a0], bQ[b0])
        psi = np.zeros((n, n), dtype=complex)
        for a in range(n):
            for b in range(n):
                if E.add(mult[a], bQ[b]) == R: psi[a, b] = 1
        psi /= np.linalg.norm(psi)
        F = np.fft.fft2(psi) / n
        prob = (np.abs(F) ** 2).ravel()
        prob /= prob.sum()
        idx = np.random.choice(n * n, p=prob)
        c, d = divmod(idx, n)
        if c == 0: continue
        k = (d * pow(c, -1, n)) % n
        if E.mul(k) == Q: return k
    return None


# ---------------------------------------------------------------- تشغيل
def timed(f, *a):
    t = time.time(); r = f(*a); return r, time.time() - t


def main():
    random.seed(7); np.random.seed(7)
    print("=== جزء 1: مقارنة الطرق الكلاسيكية (brute / BSGS / rho) ===")
    print(f"{'bits':>4} {'n':>10} | {'brute':>8} {'bsgs':>8} {'rho':>8}   (ثواني)")
    for bits in (10, 14, 18, 20):
        E = make_curve(bits)
        k = random.randrange(1, E.n); Q = E.mul(k)
        row = []
        for f in (brute, bsgs, rho):
            if f is brute and bits > 18: row.append("   --   "); continue
            r, t = timed(f, E, Q)
            row.append(f"{t:8.3f}" if r == k else "  FAIL  ")
        print(f"{bits:>4} {E.n:>10} | {' '.join(row)}")

    print("\n=== جزء 2: اختزال SAT/SMT بـ z3 (نفس k يلاقيه؟) ===")
    for bits in (6, 7, 8, 9, 10):
        E = make_curve(bits)
        k = random.randrange(1, E.n); Q = E.mul(k)
        r, t = timed(sat_solve, E, Q, 40000)
        status = "OK" if (r is not None and r % E.n == k) else ("timeout/none" if r is None else "WRONG")
        print(f"bits={bits:>2} n={E.n:>6}  z3: {t:7.2f}s  {status}")

    print("\n=== جزء 3: محاكاة Shor على منحنيات صغيرة ===")
    for bits in (5, 6, 7, 8):
        E = make_curve(bits)
        if E.n >= 400: continue
        k = random.randrange(1, E.n); Q = E.mul(k)
        r, t = timed(shor_sim, E, Q)
        print(f"bits={bits} n={E.n:>4} k={k:>4} -> {r}  ({t:.2f}s)  {'OK' if r == k else 'FAIL'}")


if __name__ == "__main__":
    main()
