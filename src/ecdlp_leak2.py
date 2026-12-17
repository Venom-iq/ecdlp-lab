"""فحوصات تسريب أعمق، مع مقارنة ضد null مبني على خلط (permutation) لتصحيح التجارب المتعددة."""
import random, numpy as np
from ecdlp_lab import make_curve

def legendre(a, p):
    return np.array([0 if v % p == 0 else (1 if pow(int(v), (p-1)//2, p) == 1 else 2) for v in a])

def mi_cols(a, b):
    n = len(a); ka, kb = a.max()+1, b.max()+1
    J = np.bincount(a*kb+b, minlength=ka*kb).reshape(ka, kb)/n
    pa, pb = J.sum(1, keepdims=True), J.sum(0, keepdims=True)
    m = J > 0
    return float((J[m]*np.log2(J[m]/(pa@pb)[m])).sum())

def run(bits, seed):
    random.seed(seed); rng = np.random.default_rng(seed)
    E = make_curve(bits); n, p = E.n, E.p
    pts = [None]; R = None
    for k in range(1, n):
        R = E.add(R, E.G); pts.append(R)
    pts = pts[1:]                       # k = 1..n-1
    X = np.array([q[0] for q in pts]); Y = np.array([q[1] for q in pts])
    ks = np.arange(1, n)
    # ميزات من Q وميزات علائقية بين kG و (k+1)G
    F = {"x%2": X % 2, "y%2": Y % 2, "x>p/2": (X > p//2)*1, "y>p/2": (Y > p//2)*1,
         "x%3": X % 3, "x%5": X % 5, "leg(x)": legendre(X, p), "leg(x+1)": legendre(X+1, p),
         "leg(x^3)": legendre(X**3 % p, p)}
    dX = (X[1:] - X[:-1]) % p
    F["dx%2"] = np.append(dX % 2, 0); F["leg(dx)"] = np.append(legendre(dX, p), 0)
    # هدف: بتات k، و k mod m
    T = {f"bit{i}": (ks >> i) & 1 for i in range(n.bit_length())}
    for m in (3, 5, 7): T[f"k%{m}"] = ks % m
    pairs = [(t, f) for t in T for f in F]
    obs = {(t, f): mi_cols(T[t].astype(int), F[f].astype(int)) for t, f in pairs}
    top = max(obs, key=obs.get)
    null = []
    for _ in range(10):
        perm = rng.permutation(len(ks))
        null.append(max(mi_cols(T[t][perm].astype(int), F[f].astype(int)) for t, f in pairs))
    # دورية: طيف فورييه لتسلسل leg(x_k)
    s = np.where(legendre(X, p) == 1, 1.0, -1.0); s -= s.mean()
    sp = np.abs(np.fft.rfft(s))**2; peak = sp[1:].max()/sp[1:].mean()
    print(f"bits={bits} n={n}: {len(pairs)} اختبار | أعلى MI={obs[top]:.6f} عند {top} | "
          f"أعلى MI تحت null={max(null):.6f} | نسبة قمة الطيف={peak:.1f} (متوقع ~ln(n)={np.log(n):.1f}+)")

for bits, seed in ((14, 1), (16, 2), (17, 3)):
    run(bits, seed)
