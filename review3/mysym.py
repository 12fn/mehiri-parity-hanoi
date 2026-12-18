# Independent re-implementation of the symbolic three-peg costs (Lemma G3.1 on shapes "tower of k-e discs + explicit
# larger discs"), with my own tower-table induction; compared with every scost call recorded from cert.py's part S.
import sys, pickle, itertools
from fractions import Fraction as Fr
from my3 import mycost
K0 = 15; N0 = 6
class Bad(Exception): pass
def lt(f, g, K):            # f < g for all k >= K, forms (a, c) = a*2^k + c ; raises if undecided
    a = g[0] - f[0]; c = g[1] - f[1]
    if a == 0: return c > 0
    v = a * 2 ** K + c
    if a > 0 and v > 0: return True
    if a < 0 and v <= 0:    # then g - f <= 0 for all k >= K
        return False
    raise Bad((f, g))
def add(f, g): return (f[0] + g[0], f[1] + g[1])
# configuration: (base, e, top) : (k - e) smallest discs on base, then top (smallest first)
def nrm(base, e, top):
    top = tuple(top)
    while top and top[0] == base: top = top[1:]; e -= 1
    return (base, e, top)
def holds(x, ev):
    base, e, top = x; p, dl = ev
    assert dl <= len(top) + 3 and e <= K0 - 5
    return base != p and all(t != p for t in top[:max(len(top) - dl, 0)])
TAB = {}; PENDING = []
def table(a, pegs, b):
    key = (a, pegs, b)
    if key not in TAB:
        v6 = mycost((a,) * 6, [(p, 0) for p in pegs], (b,) * 6); v7 = mycost((a,) * 7, [(p, 0) for p in pegs], (b,) * 7)
        A = Fr(v7 - v6, 64); TAB[key] = (A, v6 - 64 * A, v6); PENDING.append(key)
    return TAB[key][:2]
def solve(x, ev, y, K, memo, top_level_force=False):
    ev = [e for i, e in enumerate(ev) if i == 0 or ev[i - 1] != e]
    while ev and holds(x, ev[0]): ev = ev[1:]
    while ev and holds(y, ev[-1]): ev = ev[:-1]
    ev = tuple(ev)
    if not top_level_force:
        if not ev and x == y: return (Fr(0), Fr(0))
        if not x[2] and not y[2] and all(dl == 0 for _, dl in ev):
            assert x[1] == y[1] and K - x[1] >= N0
            A, C = table(x[0], tuple(p for p, _ in ev), y[0]); return (A / 2 ** x[1], C)
        if (x, ev, y) in memo: return memo[(x, ev, y)]
    def down(c):
        base, e, top = c
        return (top[-1], nrm(base, e, top[:-1])) if top else (base, (base, e + 1, ()))
    p, xs = down(x); q, ys = down(y); r = len(ev)
    hx = len(xs[2]) - xs[1]; assert hx == len(ys[2]) - ys[1]
    T = [(l, -hx, ()) for l in range(3)]
    sub = tuple((pp, max(dl - 1, 0)) for pp, dl in ev)
    blocks = lambda j, d: ev[j][1] == 0 and ev[j][0] == d
    # Bellman-Ford over nodes (peg of D, events done, source id) ; source id -1 = xs, else tower peg
    nodes = [(d, i, s) for d in range(3) for i in range(r + 1) for s in (-1, 0, 1, 2)]
    dist = {(p, 0, -1): (Fr(0), Fr(0))}
    for rnd in range(len(nodes) + 2):
        ch = False
        for (d, i, s) in nodes:
            if (d, i, s) not in dist: continue
            c = dist[(d, i, s)]; srcc = xs if s < 0 else T[s]
            for i2 in range(i, r + 1):
                if any(blocks(j, d) for j in range(i, i2)): break
                w = solve(srcc, sub[i:i2], T[0], K, memo), solve(srcc, sub[i:i2], T[1], K, memo), solve(srcc, sub[i:i2], T[2], K, memo)
                for d2 in range(3):
                    if d2 == d: continue
                    l = 3 - d - d2; c2 = add(add(c, w[l]), (0, 1))
                    if (d2, i2, l) not in dist or lt(c2, dist[(d2, i2, l)], K): dist[(d2, i2, l)] = c2; ch = True
        if not ch: break
    else: raise Bad("no convergence")
    best = None
    for (d, i, s), c in dist.items():
        if d != q or any(blocks(j, d) for j in range(i, r)): continue
        v = add(c, solve(xs if s < 0 else T[s], sub[i:], ys, K, memo))
        if best is None or lt(v, best, K): best = v
    if not top_level_force: memo[(x, ev, y)] = best
    return best
if __name__ == "__main__":
    calls = pickle.load(open('scost_calls.pkl', 'rb')); memo = {}; bad = 0
    for (x, ev, y), key in calls.items():
        mine = solve(nrm(x[2], x[3], x[1]), list(ev), nrm(y[2], y[3], y[1]), K0, memo)
        if (mine[0], 0, mine[1]) != key: bad += 1; print("DIFF", x, ev, y, mine, key)
    print(f"{len(calls)} recorded scost calls of part S recomputed independently (K0 = {K0}): {bad} differences; table entries used: {len(TAB)}")
    # my own induction for the table: variable k = n >= 7, towers e = 0, sub-towers e = 1 (hypothesis at n-1 >= 6)
    K0 = 7; okT = True; done = 0
    while PENDING:
        a, pegs, b = key = PENDING.pop(); A, C, v6 = TAB[key]; done += 1
        st = solve((a, 0, ()), [(p, 0) for p in pegs], (b, 0, ()), 7, {}, top_level_force=True)
        if st != (A, C) or v6 != A * 64 + C: okT = False; print("TABLE FAILS", key, st, (A, C))
    print(f"my tower table: {done} triples, base n = 6 by my Dijkstra, induction step n >= 7: {okT}")
    for key in sorted(TAB): print("   ", key, TAB[key][:2])
