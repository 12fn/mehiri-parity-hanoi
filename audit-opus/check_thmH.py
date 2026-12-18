"""audit-opus: independent check of Proposition 10.1 / 10.2 and Theorem H, I numerics (proof.md Section 10).
- evaluates (10.3), (10.4) in exact integers for n <= NMAX and checks (10.4) > 2 b_{n-1} + 1;
- checks Prop 10.1 against my BFS (all z in T_m) for m <= MB;
- checks (10.4) <= exact Det_a(n) from scripts/out/boundary_28.txt (n <= 29);
- checks the three Det lower bounds of Theorem I exceed b_n, c_n (n odd), d_n (n even)."""
import re
import sys
from validate_bfs import bfs, enc, gate
from walk3 import d3
from mystep import cand

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
MB = int(sys.argv[2]) if len(sys.argv) > 2 else 12

a_, b_, c_, d_ = cand(NMAX + 2)
U = {1: 1}; W = {1: 1}; Y = {1: 1}; Z = {1: 1}; be = {0: 0, 1: 1}
for m in range(2, NMAX + 1):
    x = 2 ** (m // 2 - 1)
    y = 2 ** ((m - 1) // 2)
    U[m] = 1 + min(U[m-1] + 2*x - 1, W[m-1] + x - 1, Y[m-1] + x - 1, Z[m-1] + x)
    Y[m] = y + 1 + min(U[m-1] + 2*x - 1, W[m-1] + x, Y[m-1] + x, Z[m-1] + x)
    W[m] = be[m-1] + 2*x
    Z[m] = be[m-1] + y + 2*x
    be[m] = min(y + min(U[m-1] + x - 1, W[m-1] + 2*x - 1, Y[m-1] + x, Z[m-1] + x - 1), be[m-1] + 2*y)


def deta_lb(n):
    m = n - 1
    X = 2 ** ((m + 1) // 2 - 1)
    u, w, yy, z = U[m], W[m], Y[m], Z[m]
    return 1 + 2 ** (m // 2) + min(u+z, u+yy+1, 2*u+X-1, u+w+X, 2*w+1, w+yy+X, w+z+X, 2*yy+X, yy+z+X, 2*z+X-1)


ok = True
minmargin = None
for n in range(2, NMAX + 1):
    v = deta_lb(n)
    if not v > 2 * b_[n-1] + 1:
        ok = False
        print('THM H FAILS at n=%d' % n)
    # Theorem I bounds
    k = n // 2
    detb = be[n-1] + 2 ** ((n - 1) // 2 + 1)
    if not detb > b_[n]:
        ok = False
        print('THM I (b) fails n=%d' % n)
    if n % 2 == 1:
        if not be[n-1] + 3 * 2 ** k - 1 > c_[n]:
            ok = False
            print('THM I (c) fails n=%d' % n)
    else:
        if not be[n-1] + 2 ** (k + 1) - 1 > d_[n]:
            ok = False
            print('THM I (d) fails n=%d' % n)
print('Theorem H/I inequalities (anchor system (10.3),(10.4)) hold for 2<=n<=%d: %s' % (NMAX, ok))
for n in (100, 400, 1000, NMAX):
    if n <= NMAX:
        print('  n=%d (10.4)/(2b+1) = %.6f  beta/b = %.6f' % (n, deta_lb(n) / (2 * b_[n-1] + 1), be[n-1] / b_[n-1]))

# exact Det_a from boundary_28
ex = {}
for line in open('../scripts/out/boundary_28.txt'):
    mm = re.match(r'n=(\d+) a direct=(\d+) detour=(\d+)', line)
    if mm:
        ex[int(mm[1])] = int(mm[3])
bad = [n for n in ex if n >= 2 and deta_lb(n) > ex[n]]
print('(10.4) <= exact Det_a for n<=%d: %s' % (max(ex), not bad))

# Prop 10.1 against BFS
for m in range(1, MB + 1):
    phi = m % 2
    f = (m + 1) // 2
    X1 = lambda j, q: (j,) * (f - 1) + (q,)
    anchors = [(U[m], X1(2, 1)), (W[m], X1(1, 2)), (Y[m], X1(0, 2)), (Z[m], X1(0, 1))]
    d0, pw = bfs(m, (0,) * m)
    viol = 0
    for z in gate(m, 1 - phi, 2):
        zphi = tuple(z[i-1] for i in range(1, m + 1) if i % 2 == phi)
        psi = min(kk + d3(an, zphi) for kk, an in anchors)
        if psi > d0[enc(z, pw)]:
            viol += 1
    Bm = d0[enc((1,) * m, pw)]
    print('Prop 10.1 m=%d: violations %d, beta=%d <= B=%d: %s' % (m, viol, be[m], Bm, be[m] <= Bm))
