#!/usr/bin/env python3
"""
يولّد نتائج قابلة للتكرار (CSV + رسوم) بـ seeds ثابتة:
  results/generic_timing.csv + fig_generic_timing.png      (brute / BSGS / rho مقابل حجم المنحنى)
  results/pohlig_weak.csv                                  (Pohlig-Hellman على منحنيات ضعيفة)
  results/detection_fraction.csv + fig_detection_fraction.png
الاستخدام:  python scripts/run_benchmarks.py [--quick]
"""
import argparse, csv, math, os, random, sys, time
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ecdlp_lab import make_curve, brute, bsgs, rho
from ecdlp_published import cm_curve
from ecdlp_pohlig import weak_curve, solve, ph, factor_order
from ecdlp_detect import run as detect_run

OUT = os.path.join(ROOT, "results"); os.makedirs(OUT, exist_ok=True)

def avg_time(f, E, targets):
    t = time.perf_counter()
    for k, Q in targets: assert f(E, Q) == k
    return (time.perf_counter() - t) / len(targets)

def generic(quick):
    rng = random.Random(2026); random.seed(2026); rows = []
    for bits in (16, 18, 20, 22, 24, 26, 28, 30)[: 5 if quick else 8]:
        E = cm_curve(bits, rng)
        targets = []
        for _ in range(5):
            k = random.randrange(2, E.n); targets.append((k, E.mul(k)))
        b = avg_time(brute, E, targets[:2]) if bits <= 20 else float("nan")
        rows.append([bits, E.n, b, avg_time(bsgs, E, targets), avg_time(rho, E, targets)])
        print("generic", rows[-1]); sys.stdout.flush()
    with open(f"{OUT}/generic_timing.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["bits", "n", "brute_s", "bsgs_s", "rho_s"]); w.writerows(rows)
    plt.figure(figsize=(6, 4))
    xs = [math.log2(r[1]) for r in rows]
    for j, name in ((2, "brute force"), (3, "BSGS"), (4, "Pollard rho")):
        pts = [(x, r[j]) for x, r in zip(xs, rows) if r[j] == r[j]]
        plt.semilogy(*zip(*pts), marker="o", label=name)
    plt.xlabel("log2(group order n)"); plt.ylabel("seconds per solve (avg of 5)")
    plt.title("Generic ECDLP solvers on toy curves"); plt.legend(); plt.grid(alpha=.3)
    plt.tight_layout(); plt.savefig(f"{OUT}/fig_generic_timing.png", dpi=150); plt.close()

def pohlig():
    rng = random.Random(11); random.seed(11); rows = []
    for bits in (64, 128, 256):
        p, fac = weak_curve(bits, rng); E = solve(p, fac); fo = factor_order(E.n, fac)
        ts = []
        for _ in range(3):
            k = random.randrange(1, E.n); Q = E.mul(k)
            t = time.perf_counter(); r = ph(E, Q, fo); ts.append(time.perf_counter() - t); assert r == k
        rows.append([bits, len(fo), sum(ts) / 3, f"2^{E.n.bit_length() // 2}"])
        print("pohlig", rows[-1]); sys.stdout.flush()
    with open(f"{OUT}/pohlig_weak.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["bits", "prime_factors", "ph_seconds", "rho_expected_steps"]); w.writerows(rows)

def detection(quick):
    cfg = [(2, 8, 200), (3, 13, 150), (4, 18, 1500)] + ([] if quick else [(5, 24, 1200)])
    rows = []
    for npr, bits, kern in cfg:
        rng = random.Random(1000 + npr)
        E = make_curve(bits, rng) if bits <= 18 else cm_curve(bits, rng)
        used, tot, det, det1 = detect_run(E, npr, kern, 7)
        k = 3 * npr
        rows.append([k, E.n, used, tot / used, det1, det, 100 * det1 / tot, 100 * det / tot])
        print("detect", rows[-1]); sys.stdout.flush()
    with open(f"{OUT}/detection_fraction.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["k", "n", "kernels", "solutions_per_kernel", "caught_2minor", "caught_schur", "pct_2minor", "pct_schur"])
        w.writerows(rows)
    plt.figure(figsize=(6, 4))
    ks = [r[0] for r in rows]
    plt.semilogy(ks, [max(r[7], 1e-4) for r in rows], marker="o", label="2-minor + Schur")
    plt.semilogy(ks, [max(r[6], 1e-4) for r in rows], marker="s", label="2-minor only")
    plt.xlabel("k = 3n'"); plt.ylabel("% of existing solutions detected")
    plt.title("Detection fraction of the minors method"); plt.legend(); plt.grid(alpha=.3)
    plt.tight_layout(); plt.savefig(f"{OUT}/fig_detection_fraction.png", dpi=150); plt.close()

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--quick", action="store_true")
    ap.add_argument("--only", choices=["generic", "pohlig", "detection"])
    a = ap.parse_args()
    if a.only in (None, "generic"): generic(a.quick)
    if a.only in (None, "pohlig"): pohlig()
    if a.only in (None, "detection"): detection(a.quick)
