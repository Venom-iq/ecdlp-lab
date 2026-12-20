# ECDLP Lab

[![tests](https://github.com/Venom-iq/ecdlp-lab/actions/workflows/ci.yml/badge.svg)](https://github.com/Venom-iq/ecdlp-lab/actions/workflows/ci.yml)

An empirical, educational comparison of attacks on the **elliptic curve discrete logarithm problem** (find `k` from `Q = kG`) on small curves `y² = x³ + 7 (mod p)` — the same equation form as Bitcoin's secp256k1.

> **This project does not break secp256k1 and makes no such claim.** Everything here is a re-implementation of known methods on toy-size curves, to measure how each one scales. secp256k1 has a prime group order (cofactor 1) of ~2²⁵⁶; the best known generic attacks need ~2¹²⁸ steps.

## What is in here

| File (`src/`) | What it does |
|---|---|
| `ecdlp_lab.py` | Curve arithmetic, brute force, baby-step giant-step, Pollard rho, direct SAT/SMT (z3) encoding, a classical **simulation** of Shor's algorithm |
| `ecdlp_experiments.py` | CNF size of the SAT encoding vs. curve size; first statistical leakage test |
| `ecdlp_leak2.py` | Mutual-information tests between bits of `k` and features of `Q`, with a permutation null |
| `ecdlp_pohlig.py` | Pohlig–Hellman on **deliberately weak** (smooth-order, supersingular) curves up to 256 bits |
| `ecdlp_published.py` | Implementations of published ideas: initial-minors / Schur-complement attack, index calculus with Semaev's S₃, SAT-based point decomposition |
| `ecdlp_detect.py` | Measures what fraction of existing solutions the 2-minor + Schur detector actually finds |
| `secp256k1_audit.py` | Parameter audit of real secp256k1 (order, embedding degree, the six CM twists) |

## Setup

```bash
pip install -r requirements.txt
cd src
python3 ecdlp_lab.py            # BSGS / rho / SAT / Shor-simulation tables
python3 ecdlp_pohlig.py         # Pohlig-Hellman on weak curves
python3 ecdlp_published.py A    # minors + Schur   (also: A2, A3, D3, D5, B, C)
python3 ecdlp_detect.py 12      # detection fraction for k=12 (also 6, 9, 15, 18)
python3 secp256k1_audit.py
```

Some script output labels are in Arabic; numbers and code are language-independent. Timings below are from one single-core container, so treat them as relative, not absolute.

## Results

**Classical generic attacks** (reproducible: `python scripts/run_benchmarks.py --only generic`):

![generic timing](results/fig_generic_timing.png)

Brute force is already slow at 18–20 bits. BSGS and rho both scale like √n; in this pure-Python setup BSGS is faster in wall-clock time at 14–30 bits (about 3× faster than rho at 30 bits), because rho pays for more group operations per step. Rho's real advantage is memory: it needs O(1) storage versus O(√n) for BSGS, which matters at cryptographic sizes.

**Direct SAT/SMT (z3, bit-vector encoding of double-and-add):**

| curve bits | n | result |
|---|---|---|
| 6 | 31 | 0.1 s |
| 7 | 79 | 4.2 s |
| 8 | 139 | 16 s |
| 9–10 | 313 / 967 | timeout (40 s) |

CNF size grows slowly (≈55k vars / 421k clauses at 6 bits, ≈91k / 677k at 10 bits); the solving time is what explodes.

**Shor's algorithm** (classical simulation, memory O(n²)): recovers `k` correctly for n up to ~313. It illustrates the math only; it gives no speed-up on a classical machine.

**Statistical leakage:** across ~200 tests per curve (bits of `k`, `k mod 3/5/7` vs. parity, Legendre symbols, `x mod m`, consecutive-point features, Fourier spectrum), the best mutual information was at the level of a permutation null on three curves (14, 16, 17 bits). No structure found.

**Pohlig–Hellman on weak curves** (p ≡ 2 mod 3, order p+1 smooth):

| bits | time | rho (expected steps) |
|---|---|---|
| 64 | 0.03 s | ~2³¹ |
| 128 | 0.18 s | ~2⁶³ |
| 256 | 0.95 s | ~2¹²⁷ |

This breaks *weak* curves only. secp256k1's prime order gives the attack nothing to split.

**Index calculus with Semaev S₃ (prime field):** works, but the number of S₃ solves is ≈ 0.36·n (e.g. 20,410 at n=56,431) vs. ≈300 rho steps — brute-force-like, as expected for prime fields.

**SAT-based point decomposition:** works at 9–10 bits (28–71 s) vs. milliseconds for the classical decomposition. Note: the original work (Trimoska–Ionica–Dequen) targets *binary* curves; this is an adaptation to prime fields, not a replication.

**Initial minors + Schur complement (Abdullah–Mahalanobis–Mallick):** it works on small curves, but the number of kernels needed grows fast (avg. 5.7 at 18 bits → 140 at 24 bits; 2/6–3/6 success within 400 kernels at 27–30 bits with n' = ⌈bits/5⌉, which may be slightly too small). Measured log-log slope of kernels vs. n: 0.57 (n'=⌈bits/3⌉) and 0.70 (n'=⌈bits/5⌉), on 6 targets per size — a small, noisy sample. Wall-clock time per success scaled much worse (~0.9).

**Detection-fraction measurement (`ecdlp_detect.py`, reproducible via `scripts/run_benchmarks.py --only detection`):** at roughly fixed solution density, the share of existing zero-sum k-subsets caught by the 2-minor + Schur search drops fast with k:

![detection fraction](results/fig_detection_fraction.png)

| k | solutions / kernel | caught (2-minor + Schur), benchmark script | caught, larger one-off runs |
|---|---|---|---|
| 6 | 6.7 | 41.2 % | 41.2 % |
| 9 | 6.2 | 5.1 % | 5.1 % |
| 12 | 11.2 | 0.42 % (1,500 kernels) | 0.51 % (2,500 kernels) |
| 15 | 34.9 | 0.017 % (1,200 kernels, 7 hits) | 0.027 % (2,500 kernels, 23 hits) |
| 18 | 54.8 | not run | 0 hits among ~27,000 solutions |

Differences between the two columns for k ≥ 12 are sampling noise (few hits). Every detected support was verified to be a genuine zero-sum subset. Limitations: k is a multiple of 3, one curve per k, solution densities differ between rows, and this describes one specific detector — it does not refute the authors' broader conjecture that *some* small set of minors suffices. I did not do an exhaustive literature search, so I make no priority claim for this measurement.

**secp256k1 parameter audit:** `n` is prime, cofactor 1, not anomalous, embedding degree > 100,000 (MOV impractical). The curve's own order has no small factors. One of its six CM twists has order 3²·13²·3319·22639·(220-bit prime), which matters for implementations that skip on-curve point validation (invalid-curve attacks). These are known facts, recomputed here.

## Notebooks

- `notebooks/01_bsgs_walkthrough.ipynb` — baby-step giant-step explained step by step on a toy curve, with timings and the numbers showing why it fails on secp256k1.

## Tests and reproducibility

```bash
pip install -e ".[dev]"
pytest -q                                  # 13 fast tests (~6 s): group law, solvers, S3, Pohlig-Hellman, minors, MITM counter, secp256k1 constants
python scripts/run_benchmarks.py --quick   # regenerates results/*.csv and figures with fixed seeds
```

CI runs the test suite on Python 3.10–3.12 (`.github/workflows/ci.yml`). Absolute timings depend on your machine; the shapes and ratios should reproduce.

## Roadmap

- [ ] Binary-field curves (where the published minors / SAT results live) for a like-for-like comparison
- [ ] Confidence intervals and larger samples for every scaling slope
- [ ] A 3-minor detector and a theoretical explanation for the detection-fraction decay
- [ ] Rewrite the hot loops in Rust/C or use PARI to go beyond the 31-bit numpy limit
- [ ] More Jupyter notebooks (done: `notebooks/01_bsgs_walkthrough.ipynb`; next: Pohlig–Hellman on weak curves, Pollard rho)

Contributions, corrections and replication reports are welcome — see `CONTRIBUTING.md`.

## Honest limitations

- Toy curves only (≤ ~30 bits for the published-method experiments, 256 bits only for the deliberately weak curves).
- Small samples in several experiments; no confidence intervals beyond what is stated.
- The Shor part is a classical simulation.
- Some code is research-grade and was written quickly; expect rough edges.

## References

- Trimoska, Ionica, Dequen — *Parity (XOR) Reasoning for the Index Calculus Attack* (CP 2020), arXiv:2001.11229
- Galbraith, Gebregiyorgis — *Summation polynomial algorithms for elliptic curves in characteristic two*, ePrint 2014/806
- Abdullah, Mahalanobis, Mallick — *A new method for solving the elliptic curve discrete logarithm problem*, arXiv:2005.05039
- Semaev — *Summation polynomials and the discrete logarithm problem on elliptic curves*, ePrint 2004/031
- Pohlig, Hellman (1978); Pollard (1978); Shor (1994)

## ملخص بالعربي

مشروع تعليمي يقارن هجمات ECDLP على منحنيات صغيرة بنفس صيغة secp256k1: brute force وBSGS وrho وSAT ومحاكاة Shor وPohlig–Hellman وطرق منشورة (المصفوفات وindex calculus). **المشروع ما يكسر secp256k1**، ويوضح تجريبياً ليش المنحنى الحقيقي محمي. فيه أيضاً فحص لمعاملات secp256k1 وقياس لنسبة الحلول اللي تكتشفها طريقة الـ minors.

## Support the project

This is a free, open-source educational project. If it helped you learn or you want to see more experiments like it, you can support it voluntarily. Donations are optional and do not buy any influence on results.

| Asset | Network (choose exactly this one) | Address |
|---|---|---|
| USDT | Tron (TRC20) | `TXtEUEHTvpjxjqNzjzQnQiHtTky7DNHFqM` |
| ETH | BNB Smart Chain (BEP20) | `0xc8630d0645b87c03c3144ed6b96a3197416322d7` |
| BTC | Bitcoin | `1Km3EYipxnxqtZfxTw5UKfPUuj4qrukpJf` |

Always check the network before sending: funds sent on a different network may be lost. These are deposit addresses of an exchange account, so very small amounts may fall below the exchange's minimum deposit. Verify the addresses here against the repository's README on GitHub before sending. Stars and bug reports help just as much.

## License

MIT
