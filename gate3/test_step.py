# Semantic test of gen.step (not part of the proof).  Given the generator's profiles of level m-1 as FUNCTIONS on gate
# states, recompute level m by brute force over all gate states w (first legs = profile values, second legs = the
# brute-force LB_3 matrix of explore/bnd.py) and compare with the generator's level-m profiles on every gate state.
# Expected: F and SI identical everywhere; SII: generator <= brute force (extension step), beta identical.
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'explore'))
import bnd, gen
M = int(sys.argv[1]) if len(sys.argv) > 1 else 11
lv = bnd.build(M); G = gen.run(M); LB = [lv[0].L] * 4; LB3 = {0: lv[0].L}
for k in range(1, M):
    l = lv[k]; new = [l.L]
    for r in range(1, 4):
        P = LB[r - 1]; new.append(bnd.step(l, P, l.par, l.top, P, P[:, l.prev.sep], P[l.prev.sep, :]))
    LB = new; LB3[k] = new[3]
sig = lambda t: tuple(2 - d for d in t)
for m in range(1, M + 1):
    k = m - 1; l = lv[k]; phi = m % 2; c = 1 - phi; Fp, SIp, SIIp, bp, _ = G[m - 1]; F, SI, SII, beta, _ = G[m]; D = LB3[k]
    two_mu = 2 ** gen.nd(phi, m - 1)
    W2 = l.gidx[(phi, 2)]; W0 = l.gidx[(phi, 0)]
    psiF = np.array([gen.evalprof(Fp, k, c, l.states[w]) for w in W2])
    psiS2 = np.array([gen.evalprof(SIp, k, c, l.states[w]) for w in W2])
    psiS0 = np.array([gen.evalprof(SIp, k, c, sig(l.states[w])) for w in W0])
    res = []
    # type I targets
    nF = nS = 0; tot = 0
    for zi in l.gidx[(c, 2)]:
        zp = l.states[zi]; sII = gen.evalprof(SIIp, k, phi, zp)
        dirq1 = 1 + int((psiF + D[W2, zi]).min())
        detq1 = 2 + bp + int((psiS0 + D[W0, zi]).min())
        detq2 = 2 + int((psiF[:, None] + D[np.ix_(W2, W0)] + D[W0, zi][None, :]).min())
        bF = {1: min(dirq1, detq1), 2: min(1 + bp + sII, detq2)}
        bS = {1: sII, 2: min(1 + int((psiS0 + D[W0, zi]).min()), 2 * two_mu + sII)}
        for q in (1, 2):
            z = zp + (q,); tot += 1
            nF += gen.evalprof(F, m, phi, z) != bF[q]; nS += gen.evalprof(SI, m, phi, z) != bS[q]
    # type II targets
    nlt = ngt = 0; tot2 = 0
    for zi in W2:
        zp = l.states[zi]
        b = min(1 + int((psiS0 + D[W0, zi]).min()), 2 * two_mu + gen.evalprof(SIp, k, c, zp))
        g = gen.evalprof(SII, m, c, zp + (2,)); tot2 += 1; nlt += g < b; ngt += g > b
    # beta
    best = None
    conds = {}
    for idx, w in enumerate(W2):
        st = l.states[w]; cd = tuple(st[i - 1] for i in range(k, max(k - 3, 0), -1) if i % 2 == c)
        conds.setdefault(cd, []).append(idx)
    for cd, ids in conds.items():
        A = int((psiF[ids] + psiS2[ids]).min()); Bv = int((psiF[ids] + D[W2[ids], l.sep]).min()); t = max(A, Bv)
        best = t if best is None else min(best, t)
    bb = min(1 + best, bp + 2 * two_mu)
    print(f"m={m}: F differs at {nF}/{tot}, SI differs at {nS}/{tot}; SII: gen > brute at {ngt}/{tot2} (must be 0), gen < brute at {nlt}; beta gen={beta} brute={bb} {'OK' if beta == bb else 'DIFF'}", flush=True)
