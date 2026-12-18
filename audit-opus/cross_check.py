"""audit-opus: cross-checks against the prover's code (imported read-only from a scratch copy given as argv[1]).
1. pointwise comparison of the three profiles of gen.py and of mystep.py on every gate state, m <= MP;
2. their symbolic run (cert.py machinery): anchor tower heights of the OUTPUT of gen.step on SymB are what family()
   assumes at the next level (weak point 3), and two_mu equals 2^floor((m-1)/2)."""
import sys
import itertools
sys.path.insert(0, sys.argv[1])
MP = int(sys.argv[2]) if len(sys.argv) > 2 else 14
import gen, cert, closed_forms
import mystep
from validate_bfs import gate

# ---- 1. pointwise
theirs = gen.run(MP)
P = mystep.initial()
for m in range(1, MP + 1):
    P = mystep.step(P)
    T = theirs[m]
    phi = m % 2
    diff = 0
    tot = 0
    for nm, idx, gc, fc in (('F', 0, 1 - phi, phi), ('SI', 1, 1 - phi, phi), ('SII', 2, phi, 1 - phi)):
        conds = mystep.condI(m) if nm != 'SII' else mystep.condII(m)
        for z in gate(m, gc, 2):
            v1 = gen.evalprof(T[idx], m, fc, z)
            key = tuple(z[i - 1] for i in conds)
            low = tuple(z[i - 1] for i in range(1, m - 2) if i % 2 == fc)
            v2 = mystep.psi(P[nm][key], low)
            tot += 1
            if v1 != v2:
                diff += 1
                if diff < 5:
                    print('  DIFF', nm, m, z, v1, v2)
    print('m=%d pointwise profiles gen.py vs mystep.py: %d/%d differ; beta %d/%d obj %d/%d' % (
        m, diff, tot, T[3], P['beta'], T[4], P['obj']), flush=True)

# ---- 2. heights in their symbolic run
F = cert.Form
F.K0 = 15
okh = True
for m in list(range(36, 42)) + list(range(90, 96)):
    r = m % 6
    B = cert.SymB(m)
    k = m // 2
    okh = okh and B.two_mu.at(k) == 2 ** ((m - 1) // 2)
    prev = cert.family(r - 1, m, 1 if m % 2 == 0 else 0)
    out = gen.step(m, prev, B)
    phi = m % 2
    for idx, X in ((0, phi), (1, phi), (2, 1 - phi)):
        for cond, lst in out[idx].items():
            for kap, a, po in lst:
                h = k + cert.height_off(a)
                if h != gen.nd(X, m - 3):
                    okh = False
                    print('HEIGHT MISMATCH', m, idx, cond, a, h, gen.nd(X, m - 3))
    # and what family() assumes at level m+1 for these anchors
    e2 = (2, 2) if (m + 1) % 2 == 0 else (2, 1)
    for idx, X in ((0, phi), (1, phi), (2, 1 - phi)):
        for cond, lst in out[idx].items():
            for kap, a, po in lst:
                a2 = cert.mk(a[1], a[2], e2[X] + len(a[1]))
                if (m + 1) // 2 + cert.height_off(a2) != gen.nd(X, m - 3):
                    okh = False
                    print('FAMILY HEIGHT MISMATCH', m, idx, a, a2)
print('their symbolic run: output anchor heights == #free-class discs <= m-3, family() consistent, two_mu correct: %s' % okh)
