# Independent BFS of the parity-constrained 4-peg puzzle on PHYSICAL pegs (proof.md Section 1), numpy.
# pegs: 0 = N1, 1 = N2, 2 = E (even discs only), 3 = O (odd discs only). digit 0 -> N1, 2 -> N2, 1 -> own parity peg.
import numpy as np, sys
def bfs(n, src):
    pow3 = 3 ** np.arange(n, dtype=np.int64)
    par = (np.arange(1, n + 1) % 2).astype(np.int64)          # 1 for odd discs
    dist = np.full(3 ** n, -1, dtype=np.int16)
    code0 = int(sum(int(d) * 3 ** i for i, d in enumerate(src)))
    dist[code0] = 0; fr = np.array([code0], dtype=np.int64); lvl = 0
    while len(fr):
        lvl += 1; nxt = []
        for s in range(0, len(fr), 400000):
            cs = fr[s:s + 400000]
            dg = (cs[:, None] // pow3[None, :]) % 3
            pp = np.where(dg == 0, 0, np.where(dg == 2, 1, 2 + par[None, :]))
            tops = []
            for P in range(4):
                mk = pp == P
                t = np.where(mk.any(axis=1), mk.argmax(axis=1), n)
                tops.append(t)
            for P in range(4):
                t = tops[P]; has = t < n; tc = np.minimum(t, n - 1)
                for Q in range(4):
                    if Q == P: continue
                    ok = has & (tops[Q] > t)
                    if Q >= 2: ok &= (2 + par[tc]) == Q
                    if not ok.any(): continue
                    newd = {0: 0, 1: 2, 2: 1, 3: 1}[Q]; oldd = {0: 0, 1: 2, 2: 1, 3: 1}[P]
                    nc = cs[ok] + (newd - oldd) * pow3[tc[ok]]
                    nxt.append(nc)
        if not nxt: break
        nc = np.unique(np.concatenate(nxt)); nc = nc[dist[nc] < 0]
        dist[nc] = lvl; fr = nc
    return dist
def enc(z): return sum(int(d) * 3 ** i for i, d in enumerate(z))
if __name__ == "__main__":
    # self-test against a naive dict BFS using Lemma 2.1-free physical simulation for small n
    from collections import deque
    def naive(n, src):
        def nb(x):
            pegs = {0: [], 1: [], 2: [], 3: []}
            for i in range(n, 0, -1):
                d = x[i - 1]; pegs[0 if d == 0 else 1 if d == 2 else (3 if i % 2 else 2)].append(i)
            for P in range(4):
                if not pegs[P]: continue
                t = pegs[P][-1]
                for Q in range(4):
                    if Q == P: continue
                    if Q == 2 and t % 2: continue
                    if Q == 3 and t % 2 == 0: continue
                    if pegs[Q] and pegs[Q][-1] < t: continue
                    y = list(x); y[t - 1] = {0: 0, 1: 2, 2: 1, 3: 1}[Q]; yield tuple(y)
        D = {src: 0}; q = deque([src])
        while q:
            x = q.popleft()
            for y in nb(x):
                if y not in D: D[y] = D[x] + 1; q.append(y)
        return D
    for n in range(1, 9):
        for src in ((0,) * n, (1,) * n):
            D = naive(n, src); d = bfs(n, src)
            assert len(D) == 3 ** n and all(d[enc(x)] == v for x, v in D.items()), n
    print("numpy BFS == naive physical-peg BFS for n <= 8")
