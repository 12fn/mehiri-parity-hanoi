#!/usr/bin/env python3
"""Audit script, independent of U/check_rigidity.py: enumerate all legal shuffles of the two class geodesics from X to the
target (Lemma 2.1 of U/proof.md) with a full-state legality test, and report at which configurations of the discs < n
disc n can move.  Also checks the two statements of Propositions 2.3 / 2.4 directly:
  (c)/(d): nu precedes the first move of Q;   (b): nu follows the last move of S_phi.
usage: python3 -B shuffles.py NMAX
"""
import sys

def phys(i, a):
    return 0 if a == 0 else 2 if a == 2 else (10 + i % 2)

def geodesic(pos, discs, t):
    """unique three-peg shortest path of `discs` (positions in pos, modified) to the tower on t"""
    out = []
    def go(ds, t):
        if not ds: return
        D = ds[-1]
        if pos[D] == t: go(ds[:-1], t); return
        v = 3 - pos[D] - t
        go(ds[:-1], v); out.append((D, pos[D], t)); pos[D] = t; go(ds[:-1], t)
    go(sorted(discs), t)
    return out

def legal(state, n, mv):
    i, a, b = mv
    if state[i] != a: return False
    pa, pb = phys(i, a), phys(i, b)
    return all(phys(j, state[j]) not in (pa, pb) for j in range(1, i))

def analyse(n, kind):
    if kind == 'b':
        start = {i: 1 for i in range(1, n - 2)}; start.update({n - 2: 0, n - 1: 0, n: 0}); tgt = {i: 1 for i in range(1, n + 1)}
    else:
        start = {i: 1 for i in range(1, n - 1)}; start.update({n - 1: 0, n: 0})
        tgt = {i: (1 if i % 2 == n % 2 else 2) for i in range(1, n + 1)}
    A_discs = [i for i in range(1, n + 1) if i % 2 == n % 2]; B_discs = [i for i in range(1, n + 1) if i % 2 != n % 2]
    pos = dict(start); A = geodesic(pos, A_discs, tgt[n]); B = geodesic(pos, B_discs, tgt[B_discs[-1]])
    assert all(pos[i] == tgt[i] for i in range(1, n + 1))
    la, lb = len(A), len(B)
    # states along A and B separately
    SA = [dict((i, start[i]) for i in A_discs)]
    for d, a, b in A: s = dict(SA[-1]); s[d] = b; SA.append(s)
    SB = [dict((i, start[i]) for i in B_discs)]
    for d, a, b in B: s = dict(SB[-1]); s[d] = b; SB.append(s)
    def st(i, j): s = dict(SA[i]); s.update(SB[j]); return s
    okA = [[legal(st(i, j), n, A[i]) for j in range(lb + 1)] for i in range(la)]
    okB = [[legal(st(i, j), n, B[j]) for i in range(la + 1)] for j in range(lb)]
    fw = [[0] * (lb + 1) for _ in range(la + 1)]; fw[0][0] = 1
    for i in range(la + 1):
        for j in range(lb + 1):
            if i and okA[i - 1][j]: fw[i][j] += fw[i - 1][j]
            if j and okB[j - 1][i]: fw[i][j] += fw[i][j - 1]
    bw = [[0] * (lb + 1) for _ in range(la + 1)]; bw[la][lb] = 1
    for i in range(la, -1, -1):
        for j in range(lb, -1, -1):
            if i < la and okA[i][j]: bw[i][j] += bw[i + 1][j]
            if j < lb and okB[j][i]: bw[i][j] += bw[i][j + 1]
    iN = [k for k, mv in enumerate(A) if mv[0] == n]; assert len(iN) == 1; iN = iN[0]
    js = [j for j in range(lb + 1) if fw[iN][j] and okA[iN][j] and bw[iN + 1][j]]
    crossings = sorted({tuple(st(iN, j)[i] for i in range(1, n)) for j in js})
    return la, lb, js, fw[la][lb], crossings

def canon(n, kind):
    if kind == 'b': return tuple(2 if i % 2 == n % 2 else 1 for i in range(1, n))
    return tuple(2 if (i % 2 == n % 2 or i == n - 1) else 1 for i in range(1, n))

if __name__ == '__main__':
    N = int(sys.argv[1]); ok = True
    for n in range(4, N + 1):
        for kind in ('b', 'cd'):
            la, lb, js, cnt, cr = analyse(n, kind)
            want = (js == [lb]) if kind == 'b' else (js == [1])
            good = cr == [canon(n, kind)] and want
            if kind == 'b' and n < 6: good = not good     # known exceptions n = 4, 5
            ok = ok and good and cnt > 0
            print(f"n={n:2d} {kind:2s}: |S_A|={la} |S_B|={lb} shuffles={cnt} nu after j={js} crossings={len(cr)} canonical-only={cr == [canon(n, kind)]}", flush=True)
    print("SHUFFLES:", "ALL OK" if ok else "FAILED")
