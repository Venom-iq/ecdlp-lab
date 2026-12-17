"""
تجربة: أي نسبة من «الحلول الموجودة فعلاً» (مجموعات k نقطة مجموعها O) يلتقطها فحص 2-minors / Schur؟
الفرضية الاختبارية: الطريقة تفقد أغلب الحلول كلما كبر k، وهذا يفسّر ليش تحتاج تكرارات أكثر بالحجم الكبير.
"""
import random, itertools, sys, time
import numpy as np
from ecdlp_lab import make_curve
from ecdlp_published import build_kernel, rref, vinv

def zero_sum_subsets(vals, k, n, combs):
    s = vals[combs].sum(axis=1) % n
    return combs[s == 0]

def detections(K, order, k, p, only_first_stage=False):
    """يرجع مجموعة كل الـ supports (frozenset من فهارس الصفوف الأصلية) الملتقطة بفحص 2-minors عبر مراحل Schur."""
    W = K.copy(); found = set()
    def support(w): return frozenset(order[i] for i in range(len(w)) if w[i] % p)
    stages = [-1] if only_first_stage else [-1] + list(range(0, k // 2))
    for t in stages:
        if t >= 0:
            nz = np.nonzero(W[t:, t])[0]
            if len(nz) == 0: continue
            i = t + nz[0]; W[[t, i]] = W[[i, t]]
            W[t] = W[t] * pow(int(W[t, t]), -1, p) % p
            for j in range(t + 1, k):
                if W[j, t]: W[j] = (W[j] - W[j, t] * W[t]) % p
        rows = list(range(t + 1, k)); cols = np.arange(t + 1, k)
        for a in range(len(rows)):
            for b in range(a + 1, len(rows)):
                r1, r2 = rows[a], rows[b]
                den = W[r2, cols]
                if np.any(den == 0): continue
                ratio = W[r1, cols] * vinv(den, p) % p
                o = np.argsort(ratio, kind="stable"); s = ratio[o]
                for d in np.nonzero(s[1:] == s[:-1])[0]:
                    lam = int(s[d]); w = (W[r1] - lam * W[r2]) % p
                    sp = support(w)
                    if len(sp) == k: found.add(sp)
        for r in range(k):                      # أصفار مباشرة
            if np.count_nonzero(W[r] == 0) >= k:
                sp = support(W[r])
                if len(sp) == k: found.add(sp)
    return found

def mitm_count(vals, k, n):
    """عدد المجموعات الجزئية بحجم k (من 2k عنصر) مجموعها ≡ 0 mod n، بطريقة meet-in-the-middle."""
    h = len(vals) // 2
    def table(v):
        sums = np.zeros(1, dtype=np.int64); sizes = np.zeros(1, dtype=np.int16)
        for x in v:
            sums = np.concatenate([sums, (sums + x) % n]); sizes = np.concatenate([sizes, sizes + 1])
        return sums, sizes
    sa, za = table(vals[:h]); sb, zb = table(vals[h:])
    total = 0
    for a in range(0, k + 1):
        A = sa[za == a]; B = np.sort(sb[zb == k - a])
        if len(A) == 0 or len(B) == 0: continue
        t = (-A) % n
        total += int((np.searchsorted(B, t, side="right") - np.searchsorted(B, t, side="left")).sum())
    return total

def run(E, npr, kernels, seed):
    rng = random.Random(seed); k = 3 * npr; n, p = E.n, E.p
    m = rng.randrange(2, n); E.Q = E.mul(m)
    tot = det = det1 = used = 0
    for _ in range(kernels):
        ns = rng.sample(range(1, n), 2 * k); ns_P, ns_Q = ns[:k + 1], ns[k + 1:]
        K, order = build_kernel(E, npr, ns_P, ns_Q)
        if K.shape[0] != k: continue
        vals = np.array([v % n for v in ns_P] + [(-v * m) % n for v in ns_Q], dtype=np.int64)
        tot += mitm_count(vals, k, n)
        D = detections(K, order, k, p); D1 = detections(K, order, k, p, True)
        for sp in D:                                    # كل كشف لازم يكون حل حقيقي
            assert int(vals[list(sp)].sum()) % n == 0
        det += len(D); det1 += len(D1); used += 1
    return used, tot, det, det1

if __name__ == "__main__":
    from math import comb
    from ecdlp_published import cm_curve
    cfg = {"6": (2, 8, 200), "9": (3, 13, 150), "12": (4, 18, 150), "15": (5, 24, 250), "18": (6, 30, 250)}
    kk = sys.argv[1]; npr, bits, kern = cfg[kk]
    if len(sys.argv) > 2: kern = int(sys.argv[2])
    sd = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    rng = random.Random(1000 + npr)
    E = make_curve(bits, rng) if bits <= 18 else cm_curve(bits, rng)
    t = time.time(); used, tot, det, det1 = run(E, npr, kern, 7 + sd)
    k = 3 * npr
    print(f"k={k:>2} n={E.n:>9} C/n={comb(2*k,k)/E.n:5.1f} kernels={used:>3} | حلول/kernel={tot/used:6.2f} "
          f"| 2-minor فقط: {det1} كشف ({100*det1/tot:.3f}%) | +Schur: {det} كشف ({100*det/tot:.3f}%) | {time.time()-t:.0f}s")
