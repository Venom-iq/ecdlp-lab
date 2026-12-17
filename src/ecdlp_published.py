"""
تنفيذ تجريبي للطرق المنشورة على منحنيات prime-field صغيرة (y^2 = x^3 + 7):
  A) Las Vegas + initial minors + Schur complement  (Mahalanobis, Mallick, Abdullah)
  B) Index calculus بـ Semaev S3  (Semaev; Gaudry; Diem)
  C) نفس B لكن خطوة التحليل (point decomposition) تتم بـ SAT/SMT (فكرة Trimoska et al.)
كلها على منحنيات صغيرة وللتعلم؛ الهدف قياس كيف تكبر الكلفة مقارنة بـ rho.
"""
import random, time, sys, itertools
from math import isqrt
import numpy as np
from ecdlp_lab import make_curve, rho, sqrt_mod

# ======================================================= جبر خطي mod p (numpy int64)
def vinv(a, p):
    r = np.ones_like(a); b = a % p; e = p - 2
    while e:
        if e & 1: r = r * b % p
        b = b * b % p; e >>= 1
    return r

def rref(M, p):
    M = M.copy() % p; rows, cols = M.shape; piv = []; r = 0
    for c in range(cols):
        if r >= rows: break
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: continue
        i = r + nz[0]
        M[[r, i]] = M[[i, r]]
        M[r] = M[r] * pow(int(M[r, c]), -1, p) % p
        for j in range(rows):
            if j != r and M[j, c]:
                M[j] = (M[j] - M[j, c] * M[r]) % p
        piv.append(c); r += 1
    return M[:r], piv

# ======================================================= A) initial minors
def monomials(nprime):
    return [(u, v) for u in range(nprime + 1) for v in range(nprime + 1 - u)]

def build_kernel(E, nprime, ns_P, ns_Q):
    """صفوف M: نقاط n_i P و -n_j Q ؛ ثم left-kernel بشكل [A | I]."""
    p = E.p; mons = monomials(nprime)
    pts = [E.mul(n) for n in ns_P] + [E.neg(E.mul(n * 0 + n, E.Q)) for n in ns_Q]
    M = np.zeros((len(pts), len(mons)), dtype=np.int64)
    for i, P in enumerate(pts):
        x, y = P
        for c, (u, v) in enumerate(mons):
            M[i, c] = pow(x, u, p) * pow(y, v, p) % p
    R, piv = rref(M.T.copy(), p)               # kernel of M^T = left-kernel of M
    free = [c for c in range(M.shape[0]) if c not in piv]
    K = np.zeros((len(free), M.shape[0]), dtype=np.int64)
    for a, f in enumerate(free):
        K[a, f] = 1
        for r, c in enumerate(piv): K[a, c] = (-R[r, f]) % p
    order = piv + free                            # A (غير الهوية) أولاً ثم I
    return K[:, order], order

def recover_m(E, w, order, ns_P, ns_Q):
    """من متجه w فيه k أصفار: مجموع الصفوف غير الصفرية = O → نستخرج m."""
    n = E.n; idx = [order[i] for i in range(len(w)) if w[i] % E.p]
    sP = sum(ns_P[i] for i in idx if i < len(ns_P))
    sQ = sum(ns_Q[i - len(ns_P)] for i in idx if i >= len(ns_P))
    if sQ % n == 0: return None
    m = sP * pow(sQ, -1, n) % n
    return m if E.mul(m) == E.Q else None

def two_minor_search(W, k, rows, cols, p):
    """يدور على 2-minor صفري داخل W[rows, cols] عبر تساوي النسب."""
    A = W[:, :k]
    for r1 in rows:
        for r2 in rows:
            if r2 <= r1: continue
            den = A[r2, cols]
            if np.any(den == 0): continue
            ratio = A[r1, cols] * vinv(den, p) % p
            order = np.argsort(ratio, kind="stable"); s = ratio[order]
            dup = np.nonzero(s[1:] == s[:-1])[0]
            if len(dup):
                lam = int(s[dup[0]])
                return (W[r1] - lam * W[r2]) % p
    return None

def minors_attack(E, nprime, schur=True, max_iter=2000, rng=random):
    k = 3 * nprime; p = E.p; n = E.n
    for it in range(1, max_iter + 1):
        ns = rng.sample(range(1, n), 2 * k)
        ns_P, ns_Q = ns[:k + 1], ns[k + 1:]
        K, order = build_kernel(E, nprime, ns_P, ns_Q)
        if K.shape[0] != k: continue
        W = K.copy()
        stages = [(-1)]
        if schur: stages += list(range(0, k // 2))
        for t in stages:
            if t >= 0:                                       # عمود t: اختزال Schur
                nz = np.nonzero(W[t:, t])[0]
                if len(nz) == 0: continue
                i = t + nz[0]; W[[t, i]] = W[[i, t]]
                W[t] = W[t] * pow(int(W[t, t]), -1, p) % p
                for j in range(t + 1, k):
                    if W[j, t]: W[j] = (W[j] - W[j, t] * W[t]) % p
            rows = list(range(t + 1, k)); cols = np.arange(t + 1, k)
            w = two_minor_search(W, k, rows, cols, p) if len(rows) > 1 else None
            if w is not None:
                m = recover_m(E, w, order, ns_P, ns_Q)
                if m is not None: return m, it
            if not schur: break
        # حالة: صفر مباشر داخل A
        for r in range(k):
            if np.count_nonzero(W[r] == 0) >= k:
                m = recover_m(E, W[r], order, ns_P, ns_Q)
                if m is not None: return m, it
    return None, max_iter

# ======================================================= B) index calculus بـ S3
def s3_coeffs(x1, x3, p, b=7):
    """S3(x1,x2,x3)=0 كمعادلة تربيعية بـ x2 (a=0)."""
    A = (x3 - x1) ** 2 % p
    B = (-2 * x1 * x3 * (x3 + x1) - 4 * b) % p
    C = (x1 * x1 * x3 * x3 - 4 * b * (x1 + x3)) % p
    return A, B, C

def solve_mod_n(rows, rhs, n, nun):
    """نظام خطي mod n (n أولي): يرجع قيمة المجهول الأخير (k) إذا تحدد."""
    M = np.array([r + [h] for r, h in zip(rows, rhs)], dtype=object) % n
    M = np.array(M.tolist(), dtype=np.int64)
    R, piv = rref(M, n)
    if nun - 1 in piv:
        r = piv.index(nun - 1)
        if not np.any(R[r, :nun - 1]): return int(R[r, nun])
    return None

class IndexCalculus:
    def __init__(self, E, B):
        self.E = E; p = E.p
        self.fb = []
        for x in range(1, B):
            r = (x ** 3 + 7) % p
            if pow(r, (p - 1) // 2, p) == 1: self.fb.append((x, sqrt_mod(r, p)))
        self.idx = {x: i for i, (x, _) in enumerate(self.fb)}
        self.work = 0

    def decompose_classic(self, R):
        """بحث بـ S3: لكل x1 بالقاعدة نحل تربيعية ونتحقق أن x2 بالقاعدة."""
        E, p = self.E, self.E.p
        for x1, y1 in self.fb:
            A, Bc, C = s3_coeffs(x1, R[0], p)
            self.work += 1
            if A == 0:
                roots = [(-C * pow(Bc, -1, p)) % p] if Bc else []
            else:
                disc = (Bc * Bc - 4 * A * C) % p
                if disc and pow(disc, (p - 1) // 2, p) != 1: continue
                sd = sqrt_mod(disc, p) if disc else 0
                inv2a = pow(2 * A, -1, p)
                roots = {((-Bc + sd) * inv2a) % p, ((-Bc - sd) * inv2a) % p}
            for x2 in roots:
                if x2 in self.idx:
                    rel = self.signs(R, x1, x2)
                    if rel: return rel
        return None

    def signs(self, R, x1, x2):
        E = self.E
        i, j = self.idx[x1], self.idx[x2]
        P1, P2 = self.fb[i], self.fb[j]
        for e1 in (1, -1):
            Q1 = P1 if e1 == 1 else E.neg(P1)
            for e2 in (1, -1):
                Q2 = P2 if e2 == 1 else E.neg(P2)
                if E.add(Q1, Q2) == R: return (i, e1, j, e2)
        return None

    def run(self, Q, decomposer=None, max_trials=10**6, rng=random):
        E = self.E; n = E.n; f = len(self.fb); nun = f + 1
        rows, rhs = [], []; trials = 0
        decomposer = decomposer or self.decompose_classic
        while trials < max_trials:
            a, b = rng.randrange(n), rng.randrange(1, n)
            R = E.add(E.mul(a), E.mul(b, Q)); trials += 1
            if R is None: continue
            rel = decomposer(R)
            if rel is None: continue
            i, e1, j, e2 = rel
            row = [0] * nun; row[i] += e1; row[j] += e2; row[f] = (-b) % n
            rows.append(row); rhs.append(a % n)
            if len(rows) >= nun + 3 and len(rows) % 5 == 0:
                k = solve_mod_n(rows, rhs, n, nun)
                if k is not None and E.mul(k) == Q: return k, trials, len(rows)
        return None, trials, len(rows)

# ======================================================= C) SAT point decomposition
def sat_decomposer_factory(ic, timeout_ms=20000):
    import z3
    E, p = ic.E, ic.E.p; Bnd = max(x for x, _ in ic.fb) + 1
    W = 2 * p.bit_length() + 3
    bv = lambda v: z3.BitVecVal(v, W); P_ = bv(p)
    mm = lambda a, b: z3.URem(a * b, P_)
    def decomposer(R):
        xR = bv(R[0]); x1, x2 = z3.BitVec("x1", W), z3.BitVec("x2", W)
        y1, y2 = z3.BitVec("y1", W), z3.BitVec("y2", W)
        s = z3.Solver(); s.set("timeout", timeout_ms)
        s.add(z3.ULT(x1, bv(Bnd)), z3.ULT(x2, bv(Bnd)), x1 != 0, x2 != 0, z3.ULT(y1, P_), z3.ULT(y2, P_))
        s.add(mm(y1, y1) == z3.URem(mm(mm(x1, x1), x1) + 7, P_))
        s.add(mm(y2, y2) == z3.URem(mm(mm(x2, x2), x2) + 7, P_))
        d = z3.URem(x1 + P_ - x2, P_); T1 = mm(mm(d, d), mm(xR, xR))
        m12 = mm(x1, x2); sm = z3.URem(x1 + x2, P_)
        T2 = z3.URem(2 * mm(xR, z3.URem(mm(sm, m12) + 14, P_)), P_)
        T3 = z3.URem(mm(m12, m12) + P_ - mm(bv(28), sm), P_)
        s.add(z3.URem(T1 + T3, P_) == T2)
        if s.check() != z3.sat: return None
        m = s.model(); a, b = m[x1].as_long(), m[x2].as_long()
        if a in ic.idx and b in ic.idx: return ic.signs(R, a, b)
        return None
    return decomposer

# ======================================================= تشغيل
def timed(f, *a, **k):
    t = time.time(); r = f(*a, **k); return r, time.time() - t

def part_A():
    print("== A) initial minors + Schur complement ==")
    print(f"{'bits':>4} {'n':>9} {'n_prime':>7} | {'تكرارات(kernels)':>16} {'زمن':>7} | rho(ثانية)")
    for bits, npr in ((10, 3), (12, 4), (14, 4), (16, 5), (18, 6), (20, 6)):
        random.seed(bits)
        E = make_curve(bits); k = random.randrange(2, E.n); E.Q = E.mul(k)
        (m, it), t = timed(minors_attack, E, npr, True, 3000)
        _, tr = timed(rho, E, E.Q)
        print(f"{bits:>4} {E.n:>9} {npr:>7} | {it:>16} {t:>7.2f} {'OK' if m == k else 'FAIL'} | {tr:.4f}")

def part_B():
    print("== B) index calculus (Semaev S3) ==")
    print(f"{'bits':>4} {'n':>9} {'|FB|':>5} | {'trials':>8} {'rel':>4} {'S3-solves':>10} {'زمن':>7} | rho steps~")
    for bits in (10, 12, 14, 16):
        random.seed(bits)
        E = make_curve(bits); k = random.randrange(2, E.n); Q = E.mul(k)
        ic = IndexCalculus(E, int(2.5 * E.p ** 0.5))
        (res, t) = timed(ic.run, Q)
        kk, trials, nrel = res
        print(f"{bits:>4} {E.n:>9} {len(ic.fb):>5} | {trials:>8} {nrel:>4} {ic.work:>10} {t:>7.2f} {'OK' if kk == k else 'FAIL'} | {int(isqrt(E.n)*1.25)}")

def part_C():
    print("== C) نفس index calculus لكن التحليل بـ SAT (z3) ==")
    for bits in (9, 10, 11):
        random.seed(bits)
        E = make_curve(bits); k = random.randrange(2, E.n); Q = E.mul(k)
        ic = IndexCalculus(E, int(2.5 * E.p ** 0.5))
        dec = sat_decomposer_factory(ic)
        (res, t) = timed(ic.run, Q, dec, 4000)
        kk, trials, nrel = res
        print(f"bits={bits} n={E.n} |FB|={len(ic.fb)} SAT-calls={trials} relations={nrel} time={t:.1f}s -> {'OK' if kk == k else 'FAIL/limit'}")



# ======================================================= أحجام أكبر: منحنيات بمجموعة جزئية أولية
def count_points_fast(p, chunk=1 << 21):
    cnt = 1; e = (p - 1) // 2
    for s in range(0, p, chunk):
        x = np.arange(s, min(p, s + chunk), dtype=np.int64)
        r = (x * x % p * x + 7) % p
        res = np.ones_like(r); b = r.copy(); ee = e
        while ee:
            if ee & 1: res = res * b % p
            b = b * b % p; ee >>= 1
        cnt += int((r == 0).sum()) + 2 * int((res == 1).sum())
    return cnt

def largest_prime_factor(N):
    n, f, best = N, 2, 1
    while f * f <= n:
        while n % f == 0: best, n = f, n // f
        f += 1
    return n if n > 1 else best

def make_curve_sub(bits, rng, max_cofactor=6):
    """منحنى y^2=x^3+7 مع مجموعة جزئية برتبة أولية n (يعمل الهجوم داخلها)."""
    from ecdlp_lab import Curve, is_prime
    while True:
        p = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if not is_prime(p): continue
        N = count_points_fast(p); n = largest_prime_factor(N)
        h = N // n
        if h <= max_cofactor and n > 1000:
            while True:
                x = rng.randrange(p); r = (x ** 3 + 7) % p
                if r and pow(r, (p - 1) // 2, p) == 1:
                    E0 = Curve(p, (x, sqrt_mod(r, p)), N)
                    G = E0.mul(h)
                    if G is not None: return Curve(p, G, n)

def part_A2():
    print("== A2) تكبير الحجم: أصغر n' ينجح، وعدد التكرارات والزمن مقابل rho ==")
    print(f"{'bits':>4} {'n':>10} {'n_prime':>7} {'k':>3} | {'iters':>6} {'time':>7} | rho_time")
    rng = random.Random(5)
    for bits in (14, 16, 18, 20, 22, 24):
        E = make_curve_sub(bits, rng)
        k_ = random.randrange(2, E.n); E.Q = E.mul(k_)
        _, tr = timed(rho, E, E.Q)
        for npr in range(2, 12):
            (m, it), t = timed(minors_attack, E, npr, True, 150, rng)
            if m == k_:
                print(f"{bits:>4} {E.n:>10} {npr:>7} {3*npr:>3} | {it:>6} {t:>7.2f} | {tr:.4f}"); break
            else:
                print(f"{bits:>4} {E.n:>10} {npr:>7} {3*npr:>3} | {'--':>6} {t:>7.2f}   (150 تكرار بدون نجاح)")
        sys.stdout.flush()



# ======================================================= منحنيات كبيرة بالـ CM (p ≡ 1 mod 3): رتبة معروفة بدون عدّ
def cm_curve(bits, rng, max_cofactor=6):
    from ecdlp_lab import Curve, is_prime
    while True:
        p = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if not (is_prime(p) and p % 3 == 1): continue
        # بحث مباشر عن a,b بالتحليل: a^2+3b^2=4p عبر sqrt(-3) و Euclid
        t = sqrt_mod(p - 3, p)
        a0, b0 = p, t; lim = isqrt(p)
        while b0 > lim: a0, b0 = b0, a0 % b0
        # الطريقة الموثوقة: Cornacchia لـ x^2+3y^2=4p عبر 2 كمضاعف
        c = None
        for mult in (1,):
            r0, r1 = p, t
            while r1 * r1 > 4 * p: r0, r1 = r1, r0 % r1
            rem = 4 * p - r1 * r1
            if rem % 3 == 0:
                y = isqrt(rem // 3)
                if 3 * y * y == rem: c = (r1, y)
        if c is None: continue
        a, b = c
        traces = set()
        for tt in (a, (a + 3 * b), (a - 3 * b)):
            for sgn in (1, -1):
                if tt % 2 == 0: traces.add(sgn * tt // 2 if tt not in (a,) else sgn * tt)
        traces |= {a, -a}
        # جرّب كل الرتب المرشحة على نقطة عشوائية
        while True:
            x = rng.randrange(p); r = (x ** 3 + 7) % p
            if r and pow(r, (p - 1) // 2, p) == 1: break
        E0 = Curve(p, (x, sqrt_mod(r, p)), 0)
        cands = [p + 1 - tt for tt in set(traces) | {tt // 2 for tt in (a, a + 3 * b, a - 3 * b)} | {-(tt // 2) for tt in (a, a + 3 * b, a - 3 * b)}]
        N = None
        for cand in cands:
            if cand > 0 and E0.mul(cand) is None: N = cand if N is None else min(N, cand)
        if N is None: continue
        n = largest_prime_factor(N); h = N // n
        if h <= max_cofactor and n > 1000:
            G = E0.mul(h)
            if G is not None: return Curve(p, G, n)

def part_A3():
    print("== A3) قياس تصاعد عدد التكرارات مع الحجم (متوسط 6 أهداف لكل حجم) ==")
    print(f"{'bits':>4} {'n':>11} {'n_prime':>7} | {'متوسط iters':>11} {'أقصى':>5} {'نجاح':>5} {'زمن/هدف':>8} | rho/هدف")
    rng = random.Random(21); random.seed(21)
    for bits in (18, 21, 24, 27, 30):
        E = cm_curve(bits, rng); npr = -(-bits // 5)
        its, ts, ok, trs = [], [], 0, []
        for _ in range(6):
            kk = random.randrange(2, E.n); E.Q = E.mul(kk)
            (m, it), t = timed(minors_attack, E, npr, True, 400, rng)
            _, tr = timed(rho, E, E.Q)
            ok += (m == kk); its.append(it); ts.append(t); trs.append(tr)
        print(f"{bits:>4} {E.n:>11} {npr:>7} | {sum(its)/len(its):>11.1f} {max(its):>5} {ok:>3}/6 {sum(ts)/len(ts):>8.2f} | {sum(trs)/len(trs):.4f}")
        sys.stdout.flush()


def part_D(schedule="third", bits_list=(16, 18, 20, 22, 24, 26), targets=6, cap=500):
    """تجربة مضبوطة: كم kernel نحتاج لكل نجاح، وكيف يكبر مع log2(n)؟ (طريقة minors+Schur)"""
    import math
    div = {"fifth": 5, "third": 3}[schedule]
    rng = random.Random(33); random.seed(33)
    print(f"== D) n' = ceil(bits/{div}) ==")
    print(f"{'bits':>4} {'log2 n':>7} {'n_prime':>7} | {'kernels/نجاح':>12} {'نجاح':>6} {'ثانية/نجاح':>10}")
    xs, ys = [], []
    for bits in bits_list:
        E = cm_curve(bits, rng); npr = -(-bits // div)
        its = succ = 0; tt = 0.0
        for _ in range(targets):
            kk = random.randrange(2, E.n); E.Q = E.mul(kk)
            (m, it), t = timed(minors_attack, E, npr, True, cap, rng)
            its += it; tt += t; succ += (m == kk)
        if succ:
            per = its / succ
            xs.append(math.log2(E.n)); ys.append(math.log2(per))
            print(f"{bits:>4} {math.log2(E.n):>7.1f} {npr:>7} | {per:>12.1f} {succ:>3}/{targets} {tt/succ:>10.2f}")
        else:
            print(f"{bits:>4} {math.log2(E.n):>7.1f} {npr:>7} | {'>'+str(its):>12} {succ:>3}/{targets}")
        sys.stdout.flush()
    if len(xs) >= 3:
        n_ = len(xs); mx, my = sum(xs)/n_, sum(ys)/n_
        slope = sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sum((x-mx)**2 for x in xs)
        print(f"ميل log2(kernels) مقابل log2(n): {slope:.2f}   (rho = 0.50 ; brute force = 1.00)")

if __name__ == "__main__":
    {"A": part_A, "A2": part_A2, "A3": part_A3, "D5": lambda: part_D("fifth"), "D3": lambda: part_D("third"), "B": part_B, "C": part_C}[sys.argv[1]]()
