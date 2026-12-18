# Component test (not part of the proof): the second-leg expansion of gen.py (class Ctx: three levels of Prop 3.2, token
# chains, constrained walks) must coincide with the brute-force LB_3 of explore/bnd.py (three applications of the exact
# recursion to the class-projection bound L, minimising over all gate states) for ALL pairs of boundary states of level k.
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'explore'))
import bnd, gen, h3walk
K = int(sys.argv[1]) if len(sys.argv) > 1 else 9
lv = bnd.build(K); LB = [lv[0].L] * 4
for k in range(1, K + 1):
    l = lv[k]; new = [l.L]
    for r in range(1, 4):
        P = LB[r - 1]; new.append(bnd.step(l, P, l.par, l.top, P, P[:, l.prev.sep], P[l.prev.sep, :]))
    LBk = new[min(3, k)] if k >= 3 else None      # LB_3 at level k needs k >= 3 levels below
    LB = new
    if k < 4: continue
    lo = k - 3; B = gen.NumB(k + 1); S = gen.Ctx(lo, B)       # as in the step for level m = k+1
    def node(t):
        if all(d == 1 for d in t): return gen.SEP
        for c in (0, 1):
            for j in (0, 2):
                if all((t[i - 1] == j) if i % 2 == c else (t[i - 1] in (j, 1)) for i in range(1, k + 1)):
                    return ('g', c, j, tuple((i, t[i - 1]) for i in range(k, lo, -1) if i % 2 != c))
    def low(t, X): return tuple(t[i - 1] for i in range(1, lo + 1) if i % 2 == X)
    def val(x, y):
        E = S.expand(node(x), node(y), k); best = None
        for ss, C in E.items():
            v = C
            for X in (0, 1):
                s = ss[X]; a = low(x, X); b = low(y, X)
                if s[0] == 'o': v += B.cost(a, s[1], b)
                else: v += B.cost(a, s[1], B.tower(X, s[2])) + B.cost(B.tower(X, s[3]), s[4], b)
            if best is None or v < best: best = v
        return best
    bad = 0; cnt = 0; below = 0
    for xi, x in enumerate(l.states):
        for yi, y in enumerate(l.states):
            cnt += 1; v = val(x, y); bad += (v != LBk[xi, yi])
    print(f"level {k}: {cnt} pairs of boundary states: gen.Ctx expansion == brute-force LB_3 on all but {bad}", flush=True)
