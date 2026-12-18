#!/usr/bin/env python3
# U/check_rigidity.py -- standalone checks for Section 2 of U/proof.md (the rigidity lemmas R_b, R_cd).  Standard library only.
#   A  facts (T), (H) about the classical three-peg tower transfer used in the proofs, heights <= 12
#   B  enumeration of ALL legal shuffles of the two class geodesics X_b -> sep_n and X_cd -> t_n for n <= N (default 22):
#      the position of the move of disc n (base cases n = 6, 7 resp. 4, 5 of the inductions, and a test of the lemmas beyond),
#      with the number of legal shuffles;  n = 4, 5 for (b) must be reported as NOT rigid (known exceptions, Remark 4.6 of conj4)
#   C  plain breadth-first search of the whole state graph, n <= NB (default 10): d(X, target) equals the class-projection
#      length, every shortest path 0^n -> target passes through X (n >= 6), the set of optimal crossings.
# usage: python3 check_rigidity.py [N [NB]]
import sys, time
from collections import deque

def geo(discs, start, target):
    """the classical optimal solution: three-peg shortest path from the configuration `start` to the tower on `target`"""
    pos = dict(start); out = []
    def solve(ds, t):
        if not ds: return
        D = ds[-1]
        if pos[D] == t: solve(ds[:-1], t); return
        o = 3 - pos[D] - t
        solve(ds[:-1], o); out.append((D, pos[D], t)); pos[D] = t; solve(ds[:-1], t)
    solve(sorted(discs), target)
    return out

def part_A(H=12):
    ok = True
    for f in range(1, H + 1):
        ds = list(range(1, f + 1))
        for s in range(3):
            for t in range(3):
                if s == t: continue
                v = 3 - s - t; P = geo(ds, {i: s for i in ds}, t)
                ok = ok and len(P) == 2 ** f - 1
                ok = ok and all((mv[0] == 1) == (i % 2 == 0) for i, mv in enumerate(P))          # disc 1 moves at steps 1, 3, 5, ...
                ok = ok and P[0] == (1, s, t if f % 2 else v)                                    # (Par)
                if f >= 2:   # (T): last three moves  (1: w -> v'), (2: w -> t), (1: v' -> t)  with {v', w} the two pegs != t
                    (d1, a1, b1), (d2, a2, b2), (d3, a3, b3) = P[-3:]
                    ok = ok and (d1, d2, d3) == (1, 2, 1) and a1 == a2 and b1 == a3 and b2 == t and b3 == t and {a1, b1} == {s, v}
                    # (H): first three moves (1: s -> x), (2: s -> xbar), (1: x -> xbar)
                    (d1, a1, b1), (d2, a2, b2), (d3, a3, b3) = P[:3]
                    ok = ok and (d1, d2, d3) == (1, 2, 1) and a1 == s and a2 == s and a3 == b1 and b3 == b2 and {b1, b2} == {t, v}
                if f >= 3:   # (T): the last seven moves carry the three smallest discs from one peg vv != t to t
                    L7 = P[-7:]; vv = L7[0][1]
                    ok = ok and [mv[0] for mv in L7] == [1, 2, 1, 3, 1, 2, 1] and L7[3] == (3, vv, t) and L7[1][1] == vv and vv != t
                    ok = ok and L7[0] == (1, vv, t) and L7[2][2] == L7[1][2] and L7[4][1] == L7[1][2] and L7[4][2] == vv
                    # (H): the 4th and 5th moves are (3: s -> x), (1: xbar -> s)
                    ok = ok and P[3] == (3, s, P[0][2]) and P[4] == (1, P[1][2], s)
    return ok

def setup(n, kind):
    cn = n % 2
    if kind == 'b':
        start = {i: 1 for i in range(1, n - 2)}; start.update({n - 2: 0, n - 1: 0, n: 0}); tgt = {0: 1, 1: 1}
    else:
        start = {i: 1 for i in range(1, n - 1)}; start.update({n - 1: 0, n: 0}); tgt = {cn: 1, 1 - cn: 2}
    return start, tgt
def shuffles(n, kind):
    """legal shuffles of the two class geodesics from X to the target.  Returns (class-projection length, |S_A|, |S_B|,
    list of the positions j (number of moves of the other class already made) at which the move of disc n can occur in a
    complete legal shuffle, number of legal shuffles)."""
    cn = n % 2; start, tgt = setup(n, kind); cl = {c: [i for i in range(1, n + 1) if i % 2 == c] for c in (0, 1)}
    A = geo(cl[cn], {i: start[i] for i in cl[cn]}, tgt[cn]); B = geo(cl[1 - cn], {i: start[i] for i in cl[1 - cn]}, tgt[1 - cn])
    def mins(seq, ds):
        pos = {i: start[i] for i in ds}; res = []
        cur = lambda: (min([i for i in ds if pos[i] == 0], default=n + 1), min([i for i in ds if pos[i] == 2], default=n + 1))
        res.append(cur())
        for d, a, b in seq: pos[d] = b; res.append(cur())
        return res
    mA = mins(A, cl[cn]); mB = mins(B, cl[1 - cn]); la, lb = len(A), len(B)
    def legal(mv, mo):       # Lemma 2.1: the other class must have no smaller disc on a neutral peg used by the move
        d, a, b = mv
        return all(p == 1 or mo[p // 2] > d for p in (a, b))
    okA = [[legal(A[i], mB[j]) for j in range(lb + 1)] for i in range(la)]
    okB = [[legal(B[j], mA[i]) for i in range(la + 1)] for j in range(lb)]
    fw = [[0] * (lb + 1) for _ in range(la + 1)]; fw[0][0] = 1
    for i in range(la + 1):
        for j in range(lb + 1):
            if i > 0 and okA[i - 1][j]: fw[i][j] += fw[i - 1][j]
            if j > 0 and okB[j - 1][i]: fw[i][j] += fw[i][j - 1]
    bw = [[0] * (lb + 1) for _ in range(la + 1)]; bw[la][lb] = 1
    for i in range(la, -1, -1):
        for j in range(lb, -1, -1):
            if i < la and okA[i][j]: bw[i][j] += bw[i + 1][j]
            if j < lb and okB[j][i]: bw[i][j] += bw[i][j + 1]
    iN = [i for i, mv in enumerate(A) if mv[0] == n]; assert len(iN) == 1; iN = iN[0]
    js = [j for j in range(lb + 1) if fw[iN][j] and okA[iN][j] and bw[iN + 1][j]]
    return la + lb, la, lb, js, fw[la][lb]

def part_B(N):
    ok = True; lines = []
    for n in range(4, N + 1):
        L, la, lb, js, cnt = shuffles(n, 'b'); can = js == [lb]
        if n >= 6: ok = ok and can and cnt == (2 if n % 2 == 0 else 3)
        else: ok = ok and not can                  # n = 4, 5: two optimal crossings (Remark 4.6 of ../conj4/proof.md)
        lines.append(f"   n={n:2d} (b):   {la}+{lb} moves, disc n after j={js} moves of the other class (canonical: [{lb}]), {cnt} legal shuffles")
        L, la, lb, js, cnt = shuffles(n, 'cd'); can = js == [1]
        want = (2 if n >= 5 else 1) if n % 2 else (3 if n >= 6 else 1)
        ok = ok and can and cnt == want
        lines.append(f"   n={n:2d} ({'c' if n % 2 else 'd'}):   {la}+{lb} moves, disc n after j={js} moves of the other class (canonical: [1]), {cnt} legal shuffles")
    return ok, lines

def bfs(n, src):
    """distances and numbers of shortest paths from src in H_n.  States are tuples (x_1..x_n), 1 = parity peg."""
    def nbrs(x):
        top = {}                                  # physical peg -> smallest disc
        for i in range(n, 0, -1):
            p = x[i - 1]; top[p if p != 1 else (1, i % 2)] = i
        for i in range(1, n + 1):
            a = x[i - 1]; pa = a if a != 1 else (1, i % 2)
            if top[pa] != i: continue
            for b in (0, 1, 2):
                if b == a: continue
                pb = b if b != 1 else (1, i % 2)
                if top.get(pb, n + 1) > i: yield x[:i - 1] + (b,) + x[i:]
    dist = {src: 0}; cnt = {src: 1}; q = deque([src])
    while q:
        x = q.popleft(); dx = dist[x]
        for y in nbrs(x):
            if y not in dist: dist[y] = dx + 1; cnt[y] = cnt[x]; q.append(y)
            elif dist[y] == dx + 1: cnt[y] += cnt[x]
    return dist, cnt
def part_C(NB):
    ok = True; lines = []
    for n in range(4, NB + 1):
        zero = (0,) * n; d0, c0 = bfs(n, zero)
        for kind in ('b', 'cd'):
            start, tgt = setup(n, kind); X = tuple(start[i] for i in range(1, n + 1)); T = tuple(tgt[i % 2] for i in range(1, n + 1))
            dT, cT = bfs(n, T); D = d0[T]
            # class-projection length of (X, T) = sum of the two geodesic lengths
            cl = {c: [i for i in range(1, n + 1) if i % 2 == c] for c in (0, 1)}
            Lx = sum(len(geo(cl[c], {i: start[i] for i in cl[c]}, tgt[c])) for c in (0, 1))
            through = c0[X] * cT[X] if d0[X] + dT[X] == D else 0
            gate = lambda z: all(z[j - 1] != 0 and (j % 2 != n % 2 or z[j - 1] != 1) for j in range(1, n))   # disc n may move 0 -> 1 (Lemma 2.1)
            cross = sorted(x[:n - 1] for x in d0 if x[n - 1] == 0 and gate(x[:n - 1]) and d0[x] + 1 + dT[x[:n - 1] + (1,)] == D)
            if kind == 'b': zc = tuple(2 if i % 2 == n % 2 else 1 for i in range(1, n))
            else: zc = tuple(2 if (i % 2 == n % 2 or i == n - 1) else 1 for i in range(1, n))
            g = dT[X] == Lx and (n < 6 or (through == c0[T] and cross == [zc]))
            ok = ok and g
            nm = 'b' if kind == 'b' else ('c' if n % 2 else 'd')
            lines.append(f"   n={n:2d} ({nm}): optimum {D}, d(X,target) = {dT[X]} = L: {dT[X] == Lx}; shortest paths {c0[T]}, through X {through}; optimal crossings {len(cross)}, canonical only: {cross == [zc]}")
    return ok, lines
if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 22; NB = int(sys.argv[2]) if len(sys.argv) > 2 else 10; t0 = time.time(); ok = True
    g = part_A(); ok = ok and g; print(f"A: facts (T), (H), (Par) of the three-peg tower transfer, heights 1..12: {'OK' if g else 'FAILED'}")
    g, lines = part_B(N); ok = ok and g
    print(f"B: legal shuffles, n = 4..{N}: disc n moves at the canonical position only, for (b) n >= 6 and (c)/(d) n >= 4; (b) n = 4, 5 not rigid: {'OK' if g else 'FAILED'}")
    print("\n".join(lines))
    g, lines = part_C(NB); ok = ok and g
    print(f"C: breadth-first search of H_n, n = 4..{NB}: d(X, target) = L; for n >= 6 every shortest path passes through X and the crossing is canonical: {'OK' if g else 'FAILED'}")
    print("\n".join(lines))
    print(f"CHECK RIGIDITY: {'ALL OK' if ok else 'FAILED'}   [{time.time()-t0:.0f}s]")
    sys.exit(0 if ok else 1)
