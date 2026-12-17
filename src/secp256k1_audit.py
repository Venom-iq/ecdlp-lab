"""فحص أمني لمعاملات secp256k1: انطباق شروط ECDLP + اختبار الـ twists الستة (CM بـ j=0)."""
from math import isqrt
from ecdlp_lab import is_prime
p = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
n = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

t = p + 1 - n
print("n أولي:", is_prime(n), "| cofactor = 1 | anomalous (n==p):", n == p)
# embedding degree: أصغر k بحيث p^k ≡ 1 (mod n)  (نفحص حتى 10^5)
x, k = p % n, 1
while x != 1 and k < 100000: x = x * p % n; k += 1
print("embedding degree:", k if x == 1 else "> 100000  (MOV غير عملي)")
# 4p = t^2 + 3u^2
r = (4 * p - t * t); assert r % 3 == 0; u2 = r // 3; u = isqrt(u2); assert u * u == u2
traces = set()
for s in (1, -1):
    traces |= {s * t, s * (t + 3 * u) // 2, s * (t - 3 * u) // 2}
def small_factors(N, B=10**6):
    fs, m, f = [], N, 2
    while f < B and f * f <= m:
        while m % f == 0: fs.append(f); m //= f
        f += 1 if f == 2 else 2
    return fs, m
print("\nالـ twists الستة (رتبة = p+1-trace):")
for tr in sorted(traces):
    N = p + 1 - tr
    fs, rest = small_factors(N)
    tag = " <- المنحنى نفسه" if N == n else ""
    print(f"  bits={N.bit_length()}  عوامل صغيرة(<10^6): {fs}  المتبقي {rest.bit_length()} بت، أولي؟ {is_prime(rest)}{tag}")
