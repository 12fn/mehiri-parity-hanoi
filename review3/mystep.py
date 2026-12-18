# Independent brute-force evaluation of the WRITTEN step (derivation.md Section 4, Remark) on every gate state:
# previous-level profiles as functions (gen.evalprof), look-ahead bound LB recomputed here from Prop 3.2 + (2.1)
# over all waypoint STATES (no tokens, no anchors, no explore/ code).  usage: python3 mystep.py GENDIR M [m0]
import sys, itertools, functools
from collections import deque
GD = sys.argv[1]; sys.path.insert(0, GD)
import gen
M = int(sys.argv[2]); m0 = int(sys.argv[3]) if len(sys.argv) > 3 else 1
cls = lambda i: i % 2
@functools.lru_cache(None)
def gate(k, c, j):
    free = [i for i in range(1, k + 1) if cls(i) != c]; out = []
    for ch in itertools.product((j, 1), repeat=len(free)):
        z = [j] * k
        for i, d in zip(free, ch): z[i - 1] = d
        out.append(tuple(z))
    return tuple(out)
@functools.lru_cache(None)
def d3all(n):
    D = {}
    for src in itertools.product(range(3), repeat=n):
        dist = {src: 0}; q = deque([src])
        while q:
            s = q.popleft()
            for i in range(n):
                if s[i] in s[:i]: continue
                for g in range(3):
                    if g != s[i] and g not in s[:i]:
                        t = s[:i] + (g,) + s[i + 1:]
                        if t not in dist: dist[t] = dist[s] + 1; q.append(t)
        for t, v in dist.items(): D[(src, t)] = v
    return D
def L(x, y):
    xo = x[0::2]; yo = y[0::2]; xe = x[1::2]; ye = y[1::2]            # discs 1,3,.. / 2,4,..
    return d3all(len(xo))[(xo, yo)] + d3all(len(xe))[(xe, ye)]
def Gamma(k, a, b):          # gate of disc k between positions a, b: states of k-1 discs
    if {a, b} == {0, 2}: return ((1,) * (k - 1),)
    a1 = a if b == 1 else b
    return gate(k - 1, cls(k), 2 - a1)
def make_LB(lo):
    @functools.lru_cache(None)
    def LB(x, y):
        k = len(x)
        if k == lo: return L(x, y)
        p, q = x[-1], y[-1]; xs, ys = x[:-1], y[:-1]
        if p == q: return LB(xs, ys)
        r = 3 - p - q
        best = 1 + min(LB(xs, z) + LB(z, ys) for z in Gamma(k, p, q))
        Z2 = Gamma(k, r, q); B2 = [LB(z2, ys) for z2 in Z2]
        for z1 in Gamma(k, p, r):
            a = LB(xs, z1)
            if 2 + a >= best: continue
            v = 2 + a + min(LB(z1, z2) + b for z2, b in zip(Z2, B2))
            if v < best: best = v
        return best
    return LB
lv = gen.run(M); bad = 0
for m in range(m0, M + 1):
    Fp, SIp, SIIp, bp = lv[m - 1][:4]; F, SI, SII, beta, obj = lv[m]
    phi = cls(m); c = 1 - phi; lo = max(m - 4, 0); LB = make_LB(lo); mu2 = 2 ** len([i for i in range(1, m) if cls(i) == phi])
    PF = lambda w: gen.evalprof(Fp, m - 1, c, w); PSI = lambda w: gen.evalprof(SIp, m - 1, c, w); PSII = lambda w: gen.evalprof(SIIp, m - 1, phi, w)
    mir = lambda w: tuple(2 - d for d in w)
    T = gate(m - 1, phi, 2); sT = gate(m - 1, phi, 0); sep = (1,) * (m - 1)
    vF = {w: PF(w) for w in T}; vSI = {w: PSI(w) for w in T}; vSIs = {w: PSI(mir(w)) for w in sT}
    cnt = {'F': [0, 0, 0], 'SI': [0, 0, 0], 'SII': [0, 0, 0]}        # equal, gen smaller, gen LARGER (= not the written step / unsound)
    def rec(nm, mine, theirs):
        cnt[nm][0 if mine == theirs else 1 if theirs < mine else 2] += 1
    for zp in gate(m - 1, c, 2):                     # z' in T'_{m-1}
        dirv = 1 + bp + PSII(zp)
        detv = 2 + min(vF[w1] + min(LB(w1, w2) + LB(w2, zp) for w2 in sT) for w1 in T)
        rec('F', min(dirv, detv), gen.evalprof(F, m, phi, zp + (2,)))
        a = 1 + min(vF[w] + LB(w, zp) for w in T); b = 2 + bp + min(vSIs[w] + LB(w, zp) for w in sT)
        rec('F', min(a, b), gen.evalprof(F, m, phi, zp + (1,)))
        rec('SI', PSII(zp), gen.evalprof(SI, m, phi, zp + (1,)))
        rec('SI', min(1 + min(vSIs[w] + LB(w, zp) for w in sT), 2 * mu2 + PSII(zp)), gen.evalprof(SI, m, phi, zp + (2,)))
    for zp in T:                                     # z' in T_{m-1}, z = z'.2 in T'_m
        rec('SII', min(1 + min(vSIs[w] + LB(w, zp) for w in sT), 2 * mu2 + vSI[zp]), gen.evalprof(SII, m, c, zp + (2,)))
    groups = {}
    for w in T: groups.setdefault(tuple(w[i - 1] for i in range(m - 1, max(m - 4, 0), -1) if cls(i) == c), []).append(w)
    bb = min(max(min(vF[w] + vSI[w] for w in g), min(vF[w] + LB(w, sep) for w in g)) for g in groups.values())
    mybeta = min(1 + bb, bp + 2 * mu2)
    tm = tuple(1 if cls(i) == phi else 2 for i in range(1, m + 1))
    okb = mybeta == beta and obj == gen.evalprof(F, m, phi, tm)
    flag = cnt['F'][1] or cnt['F'][2] or cnt['SI'][1] or cnt['SI'][2] or cnt['SII'][2] or not okb
    bad += bool(flag)
    print(f"m={m}: [equal, gen<written, gen>written]  F {cnt['F']}  SI {cnt['SI']}  SII {cnt['SII']} (gen<written allowed for SII)  beta gen={beta} written={mybeta}  {'DEVIATION' if flag else 'ok'}", flush=True)
print(GD, "levels with a deviation from the written step:", bad)
