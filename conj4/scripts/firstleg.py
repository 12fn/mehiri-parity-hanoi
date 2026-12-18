#!/usr/bin/env python3
"""Certificate for Lemma 4.1 of conj4/proof.md: for the pairs (0^(n-1), z_c) (n odd) and (0^(n-1), z_d) (n even),
Dir < Det, i.e. disc n-1 moves exactly once (N1 -> N2, at sep_(n-2)) on every shortest path from 0^(n-1) to z_c / z_d.

 (c), n = 2k+1:  Det >= U_(2k) + 2^k - 1   (anchor constant U of ../proof.md (10.3)),   Dir <= b_(2k-1) + 2^k.
       needed:  U_(2k) >= b_(2k-1) + 2.   Checked here: exactly for 2 <= k <= 200; for 2k >= 20 it also follows from
       U_(2k) >= (99/100)(7/3) 2^k  (Theorem H, step (ii), certified by ../../scripts/anchor_a.py) and b_(2k-1) <= (27/7) 2^(k-1) (Lemma 7.1).
       (k = 1, n = 3: the pair is (00, 22), objective (a) for two discs: Dir = 3 < Det = 4.)
 (d), n = 2k:    Det >= 2^(k+1) - 2 (class projection),  Dir <= b_(2k-2) + 2^(k-1) <= 2^(k+1) - 3 (Lemma 7.1).  Checked for k <= 200.
Optional (argument M): compare with the exact Dir and Det for n <= M+1 computed from the exact boundary metric (explore/bnd.py)."""
import sys, os
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, '..', '..')
sys.path.insert(0, os.path.join(R, 'scripts'))
from candidates import abcd
from anchor_a import system, AL, BUB
K = 200
U, W, Y, Z, be = system(2 * K + 2)
ok = True
marg = []
for k in range(2, K + 1):
    good = U[2 * k] >= abcd(2 * k - 1)[1] + 2; ok = ok and good
    if k <= 12: marg.append(U[2 * k] - abcd(2 * k - 1)[1])
print("(c): U_(2k) - b_(2k-1) for k = 2..12:", marg)
print("(c): U_(2k) >= b_(2k-1) + 2 for 2 <= k <= %d (exact evaluation of (10.3)): %s" % (K, ok))
# asymptotic form: U_(2k) >= AL['U'][0] 2^k for 2k >= 20 (Theorem H (i),(ii)); b_(2k-1) <= BUB[1] 2^(k-1)
A = AL['U'][0] - BUB[1] / 2
sym = A > 0 and A * 2 ** 10 >= 2 and all(U[2 * k] >= AL['U'][0] * 2 ** k for k in range(10, K + 1))
print("(c): symbolic: (99/100)(7/3) - 27/14 = %s > 0 and (that) * 2^10 >= 2; U_(2k) >= (99/100)(7/3) 2^k re-checked for 10 <= k <= %d: %s" % (A, K, sym))
okd = all(abcd(2 * k - 2)[1] + 2 ** (k - 1) <= 2 ** (k + 1) - 3 for k in range(1, K + 1))
print("(d): b_(2k-2) + 2^(k-1) <= 2^(k+1) - 3 for 1 <= k <= %d: %s" % (K, okd))
ok = ok and sym and okd
if len(sys.argv) > 1:
    M = int(sys.argv[1]); sys.path.insert(0, os.path.join(R, 'explore'))
    import bnd, numpy as np
    lv = bnd.build(M); D = bnd.exact_metric(lv, M)
    for n in range(3, M + 2):
        m = n - 2                               # level of the gate recursion for disc n-1
        l = lv[m]; Dm = D[m]; s0 = l.idx[bnd.pure(m, 0, 0)]; sp = l.sep; c = (n - 1) % 2   # class of disc n-1
        # z' = restriction of z_c / z_d to the discs <= n-2: class of n (odd for (c), even for (d)) on N2, the other class on its parity peg
        zp = l.idx[tuple(2 if i % 2 == n % 2 else 1 for i in range(1, m + 1))]
        Dir = int(Dm[s0, sp]) + 1 + int(Dm[sp, zp])
        G2 = l.gidx[(c, 2)]; G0 = l.gidx[(c, 0)]
        first = Dm[s0, G2]                                           # d(0, u1)
        mid = (first[:, None] + Dm[np.ix_(G2, G0)]).min(axis=0)      # min_u1 d(0,u1)+d(u1,u2)
        Det = 2 + int((mid + Dm[G0, zp]).min())
        k = (n - 1) // 2 if n % 2 else n // 2
        lb = U[n - 1] + 2 ** k - 1 if n % 2 else 2 ** (k + 1) - 2
        good = Dir < Det and (lb <= Det) and Dir == abcd(n - 2)[1] + (2 ** k if n % 2 else 2 ** (k - 1))
        ok = ok and good
        print(f"n={n} ({'c' if n%2 else 'd'}): exact Dir={Dir} Det={Det} lower bound for Det={lb}  {'OK' if good else 'FAIL'}", flush=True)
print("FIRST-LEG CERTIFICATE:", "OK" if ok else "FAIL")
