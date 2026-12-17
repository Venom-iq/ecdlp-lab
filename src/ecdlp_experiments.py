"""تجارب إضافية: (1) حجم CNF مع حجم المنحنى  (2) فحص تسريب إحصائي بين k و Q"""
import random, math, z3
from collections import Counter
from ecdlp_lab import make_curve, sat_solve

def cnf_size(E, Q):
    s = sat_solve(E, Q, build_only=True)
    g = z3.Goal(); g.add(*s.assertions())
    t = z3.Then('simplify', 'bit-blast', 'tseitin-cnf')
    cl = t(g)[0]
    vars_ = set()
    for c in cl:
        for l in (c.children() if z3.is_or(c) else [c]):
            vars_.add(str(l.children()[0]) if z3.is_not(l) else str(l))
    return len(vars_), len(cl)

def mi(xs, ys):
    n = len(xs); cx, cy, cxy = Counter(xs), Counter(ys), Counter(zip(xs, ys))
    return sum(c/n*math.log2((c/n)/((cx[a]/n)*(cy[b]/n))) for (a, b), c in cxy.items())

random.seed(3)
print("== (1) حجم CNF ==")
print("bits   n   vars    clauses")
for bits in (6, 8, 10):
    E = make_curve(bits); k = random.randrange(1, E.n); Q = E.mul(k)
    v, c = cnf_size(E, Q)
    print(f"{bits:>3} {E.n:>6} {v:>7} {c:>9}")

print("\n== (2) تسريب إحصائي: معلومات مشتركة (بت) بين بتات k وخصائص Q ==")
E = make_curve(16); n, p = E.n, E.p
ks = range(1, n); Qs = [E.mul(k) for k in ks]
feats = {"x%2": [q[0] % 2 for q in Qs], "y%2": [q[1] % 2 for q in Qs],
         "x>p/2": [q[0] > p//2 for q in Qs], "x%3": [q[0] % 3 for q in Qs],
         "y>p/2": [q[1] > p//2 for q in Qs]}
nb = n.bit_length(); best = (0, None)
for i in range(nb):
    kb = [(k >> i) & 1 for k in ks]
    for name, f in feats.items():
        m = mi(kb, f)
        if m > best[0]: best = (m, (i, name))
print(f"n={n}: أعلى معلومات مشتركة = {best[0]:.6f} بت عند {best[1]}")
print(f"(للمقارنة: ضجيج العينة المتوقع ~ {1/(2*math.log(2)*n):.6f}؛ التسريب الحقيقي يعني قيمة قريبة من 1)")
