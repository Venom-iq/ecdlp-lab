"""
Pohlig-Hellman: هجوم حقيقي على منحنيات رتبتها smooth (ضعيفة عمداً).
y^2 = x^3 + 7 مع p ≡ 2 (mod 3) تكون supersingular ورتبتها p+1 بالضبط، فنقدر نختار p+1 smooth.
secp256k1 رتبته n أولية → ما يتفكك لأجزاء صغيرة → الهجوم يرجع للمسألة الكاملة.
"""
import random, time
from math import prod
from ecdlp_lab import Curve, is_prime, sqrt_mod

SMALL = [q for q in range(5, 4100) if is_prime(q)]

def weak_curve(bits, rng):
    while True:
        m, fac = 12, {2: 2, 3: 1}
        while m.bit_length() < bits:
            q = rng.choice(SMALL); m *= q; fac[q] = fac.get(q, 0) + 1
        p = m - 1
        if m.bit_length() == bits and is_prime(p) and p % 3 == 2 and p % 4 == 3:
            return p, fac

def solve(p, fac):
    N = p + 1
    while True:
        x = random.randrange(p); r = (x**3 + 7) % p
        if pow(r, (p-1)//2, p) == 1:
            G = (x, sqrt_mod(r, p)); break
    E = Curve(p, G, N)
    # رتبة G الحقيقية
    order = N
    for q in fac:
        while order % q == 0 and E.mul(order // q) is None: order //= q
    E.n = order
    return E

def m0(E, k, P):
    return None if P is None else E.mul(k, P)   # E.mul يعتبر None = G، فنتعامل مع اللانهاية يدوياً

def ph(E, Q, fac_order):
    """يحل k من Q=kG عبر Pohlig-Hellman: لكل q^e نحل بالتدريج رقم رقم بـ brute صغير."""
    n = E.n; residues, mods = [], []
    for q, e in fac_order.items():
        qe = q**e; cofactor = n // qe
        g = E.mul(cofactor); h = m0(E, cofactor, Q)
        gq = m0(E, q**(e-1), g)                     # مولّد المجموعة الجزئية برتبة q
        table = {}; R = None
        for d in range(q): table[R] = d; R = E.add(R, gq)
        x = 0
        for i in range(e):                          # نكتشف الرقم i بالأساس q
            T = E.add(h, E.neg(m0(E, x, g)))
            T = m0(E, q**(e-1-i), T)
            x += table[T] * q**i
        residues.append(x); mods.append(qe)
    # CRT
    k, M = 0, 1
    for r, m in zip(residues, mods):
        k += M * ((r - k) * pow(M, -1, m) % m); M *= m
    return k % n

def factor_order(n, fac):
    out = {}
    for q in fac:
        while n % q == 0: out[q] = out.get(q, 0) + 1; n //= q
    assert n == 1, "رتبة فيها عامل كبير"
    return out

if __name__ == "__main__":
    rng = random.Random(11); random.seed(11)
    print(f"{'bits':>5} {'عدد العوامل':>11} {'PH (ثانية)':>11} {'rho المتوقع (خطوات)':>22}  صح؟")
    for bits in (32, 64, 128, 256):
        p, fac = weak_curve(bits, rng)
        E = solve(p, fac); fo = factor_order(E.n, fac)
        k = random.randrange(1, E.n); Q = E.mul(k)
        t = time.time(); r = ph(E, Q, fo); dt = time.time() - t
        print(f"{bits:>5} {len(fo):>11} {dt:>11.3f} {'~2^%d' % (E.n.bit_length()//2):>22}  {r == k}")
