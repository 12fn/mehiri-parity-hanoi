#!/usr/bin/env python3
"""Reads the output of ./cross (or ./cross2) and checks the statements of conj4/proof.md, Sections 5 and 6.

  usage: python3 check_cross.py CROSSFILE [COUNTFILE]
     CROSSFILE: output of `cross M MC SLACK` (SLACK >= 1)       COUNTFILE: any output of cross/boundary that contains counts
For every n in CROSSFILE and every objective X in {b; c (n odd); d (n even)} it checks
  (V)  optimum = candidate value (b_n, c_n, d_n);
  (U)  n >= 6: exactly one optimal crossing, and it is the canonical one (z_b, z_c, z_d); every other gate state has excess >= 1 (>= 2 for n >= 10);
       n <= 5: prints the exceptions;
  (L)  the two legs at the canonical crossing have the lengths stated in Lemmas 4.1, 4.2;
  (N)  when counts are present: N(0,z) and N(z,t') at the canonical crossing are as in Lemmas 4.1, 4.2.
Then it evaluates the numbers of optimal solutions by Theorems 4.3 and 5.1 (unique crossing => recursion), starting from the directly
counted values for n <= 5, and compares them with the direct counts of COUNTFILE and with the corrected Conjecture 4."""
import sys, os, re
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'scripts'))
from candidates import abcd
def h(k): return 2 ** k - 1
def nu_conj(n):
    """corrected Conjecture 4: (nu_a, nu_b, nu_c, nu_d)"""
    def nb(j):
        if j <= 3: return 1
        if j == 4: return 3
        return (2 if j % 2 == 0 else 3) * nb(j - 3)
    na = nb(n - 1) ** 2
    nc = nb(n - 1) if n % 2 == 0 else (2 * nb(n - 2) if n >= 3 else 1)
    nd = nb(n - 1) if n % 2 == 1 else (3 * nb(n - 2) if n >= 6 else 1)
    return (na, nb(n), nc, nd)
obj = {}; cross = {}; prof = {}
for line in open(sys.argv[1]):
    m = re.match(r"n=(\d+) ([abcd]) direct=(\d+) detour=(\d+|NA)(?: count=(\d+))?", line)
    if m: obj[(int(m.group(1)), m.group(2))] = (int(m.group(3)), None if m.group(4) == 'NA' else int(m.group(4)), None if m.group(5) is None else int(m.group(5))); continue
    m = re.match(r"\s+cross n=(\d+) ([bcd]) z=(\d+) d1=(\d+) d2=(\d+) excess=(\d+)(?: N1=(\d+) N2=(\d+))?", line)
    if m: cross.setdefault((int(m.group(1)), m.group(2)), []).append((m.group(3), int(m.group(4)), int(m.group(5)), int(m.group(6)), m.group(7) and int(m.group(7)), m.group(8) and int(m.group(8)))); continue
    m = re.match(r"\s+profile n=(\d+) ([bcd]) free=(\d+) \S+: ([\d ]+?)\s+optimal_crossings=(\d+) zstar_excess=(-?\d+)", line)
    if m: prof[(int(m.group(1)), m.group(2))] = ([int(x) for x in m.group(4).split()], int(m.group(5)), int(m.group(6)))
counts = {}
for f in sys.argv[1:]:
    for line in open(f):
        m = re.match(r"n=(\d+) ([abcd]) direct=(\d+) detour=(\d+) count=(\d+)", line)
        if m: counts[(int(m.group(1)), m.group(2))] = int(m.group(5))
def canon(n, o):
    """canonical crossing, digits of the discs n-1, ..., 1"""
    c = n % 2
    z = [2 if i % 2 == c else 1 for i in range(1, n)]          # class of n on N2, the other class on its parity peg
    if o in 'cd': z[n - 2] = 2                                # (c), (d): disc n-1 on N2 as well
    return ''.join(map(str, z[::-1]))
nmax = max(n for n, _ in obj); okV = okU = okL = okN = True; exc = []; minexc = {}
for n in range(2, nmax + 1):
    for o in ['b', 'c' if n % 2 else 'd']:
        di, de, _ = obj[(n, o)]; cand = abcd(n)['abcd'.index(o)]
        if di != cand or (de is not None and not di < de): okV = False; print("VALUE FAIL", n, o)
        pr, nopt, zex = prof[(n, o)]; cr = cross[(n, o)]; opt = [t for t in cr if t[3] == 0]
        assert len(opt) == nopt
        zc = canon(n, o); can = [t for t in cr if t[0] == zc]
        if n >= 6:
            good = nopt == 1 and zex == 0 and len(can) == 1 and can[0][3] == 0 and min(pr) >= 1
            if not good: okU = False; print("UNIQUENESS FAIL", n, o, nopt, zex, pr)
            minexc[(n, o)] = min(pr)
        elif not (nopt == 1 and zex == 0): exc.append((n, o, [(t[0], t[4], t[5]) for t in opt]))
        if zex == 0:
            k = n // 2; z, d1, d2, e, N1, N2 = can[0]
            if o == 'b': e1 = abcd(n - 1)[2 if n % 2 == 0 else 3]; e2 = h((n - 1) // 2)
            elif o == 'c': e1 = abcd(n - 2)[1] + 2 ** k; e2 = h(k) + h(k - 1)
            else: e1 = abcd(n - 2)[1] + 2 ** (k - 1); e2 = 2 * h(k - 1)
            if (d1, d2) != (e1, e2): okL = False; print("LEG FAIL", n, o, d1, d2, e1, e2)
            if N1 is not None and n >= 6:
                x1 = counts[(n - 1, 'c' if n % 2 == 0 else 'd')] if o == 'b' else counts[(n - 2, 'b')]
                x2 = {'b': 1, 'c': 2, 'd': 3}[o]
                if (N1, N2) != (x1, x2): okN = False; print("COUNT-AT-CROSSING FAIL", n, o, N1, N2, x1, x2)
print("file:", sys.argv[1], " largest n:", nmax)
print("(V) optimum = candidate for (b), (c) n odd, (d) n even, all n <= %d: %s" % (nmax, okV))
print("(U) unique optimal crossing = canonical crossing (every other gate state has excess >= 1), for all 6 <= n <= %d: %s" % (nmax, okU))
print("    smallest excess of a non-canonical gate state: 1 for (n, objective) in", sorted(k for k, v in minexc.items() if v == 1), "; 2 for all other 6 <= n <= %d: %s" % (nmax, all(v in (1, 2) for v in minexc.values())))
print("    exceptions for n <= 5 (objective, optimal crossings z with N(0,z), N(z,t') when available):")
for e in exc: print("     ", e)
print("(L) leg lengths at the canonical crossing as in Lemmas 4.1, 4.2: %s" % okL)
if any(t[4] is not None for v in cross.values() for t in v): print("(N) N(0,z) and N(z,t') at the canonical crossing as in Lemmas 4.1, 4.2 (n >= 6, where counts are present): %s" % okN)
# ---- numbers of optimal solutions through Theorems 4.3 and 5.1
BASE = {1: (1, 1, 1, 1), 2: (1, 1, 1, 1), 3: (1, 1, 2, 1), 4: (1, 3, 1, 1), 5: (9, 3, 2, 3)}     # direct counts (Table 2 of the paper; ../scripts/out/boundary_28.txt)
nu = dict(BASE); okC = True; okD = True; nd = 0
for n in range(6, nmax + 1):
    if not okU: break
    b = nu[n - 1][2] if n % 2 == 0 else nu[n - 1][3]
    c = nu[n - 1][1] if n % 2 == 0 else 2 * nu[n - 2][1]
    d = 3 * nu[n - 2][1] if n % 2 == 0 else nu[n - 1][1]
    nu[n] = (nu[n - 1][1] ** 2, b, c, d)
for n in sorted(nu):
    if nu[n] != nu_conj(n): okC = False; print("CONJECTURE 4 (corrected) MISMATCH", n, nu[n], nu_conj(n))
    for i, o in enumerate('abcd'):
        if (n, o) in counts:
            nd = max(nd, n)
            if counts[(n, o)] != nu[n][i]: okD = False; print("DIRECT COUNT MISMATCH", n, o, counts[(n, o)], nu[n][i])
print("numbers of optimal solutions from Theorems 4.3, 5.1 for n <= %d equal the corrected Conjecture 4: %s" % (max(nu), okC))
if counts: print("... and equal the direct counts (Proposition 3.3 of ../proof.md) for n <= %d: %s" % (nd, okD))
print("n : nu_a nu_b nu_c nu_d")
for n in sorted(nu): print(n, ':', *nu[n])
