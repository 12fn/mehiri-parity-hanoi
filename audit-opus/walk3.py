"""Independent implementation (audit-opus) of constrained three-peg walk costs.

cost(x, ev, y): shortest walk in the classical 3-peg Hanoi graph from x to y passing, in order,
through configurations satisfying the events ev = ((p, delta), ...): "no disc except possibly
the delta largest is on peg p".  Configurations are tuples of digits, smallest disc first.

Implemented by my own recursion on the largest disc (written from the statement of Lemma G3.1,
not from h3walk.py), and checked against a plain layered BFS (bfs_cost).
"""
import heapq
import itertools
import random
import sys
from collections import deque
from functools import lru_cache

sys.setrecursionlimit(100000)


def sat(u, e):
    p, d = e
    n = len(u)
    return all(u[i] != p for i in range(max(0, n - d)))


def normalize(ev):
    # merge equal consecutive events (W4) -- exact
    out = []
    for e in ev:
        if not out or out[-1] != e:
            out.append(e)
    return tuple(out)


@lru_cache(maxsize=None)
def cost(x, ev, y):
    n = len(x)
    assert len(y) == n
    if n == 0:
        return 0
    ev = normalize(ev)
    # strip head events satisfied by x, tail events satisfied by y (exact)
    while ev and sat(x, ev[0]):
        ev = ev[1:]
    while ev and sat(y, ev[-1]):
        ev = ev[:-1]
    r = len(ev)
    if r == 0 and x == y:
        return 0
    xs, ys = x[:-1], y[:-1]
    p, q = x[-1], y[-1]
    evm = tuple((pp, max(d - 1, 0)) for (pp, d) in ev)
    blocks = [(d == 0) for (pp, d) in ev]
    tw = {j: (j,) * (n - 1) for j in range(3)}
    # Dijkstra over states (peg of D, #events done, smaller-disc config label)
    start = (p, 0, 'S')
    dist = {start: 0}
    pq = [(0, 0, start)]
    best = None
    cnt = itertools.count()
    while pq:
        dd, _, st = heapq.heappop(pq)
        if dist.get(st, None) != dd:
            continue
        if best is not None and dd >= best:
            break
        d, i, s = st
        src = xs if s == 'S' else tw[s]
        # final edge
        if d == q:
            ok = all(not (blocks[t] and ev[t][0] == d) for t in range(i, r))
            if ok:
                c = dd + cost(src, evm[i:r], ys)
                if best is None or c < best:
                    best = c
        for d2 in range(3):
            if d2 == d:
                continue
            l = 3 - d - d2
            for i2 in range(i, r + 1):
                if i2 > i and blocks[i2 - 1] and ev[i2 - 1][0] == d:
                    break
                w = dd + 1 + cost(src, evm[i:i2], tw[l])
                st2 = (d2, i2, l)
                if st2 not in dist or w < dist[st2]:
                    dist[st2] = w
                    heapq.heappush(pq, (w, next(cnt), st2))
    assert best is not None
    return best


def d3(x, y):
    return cost(x, (), y)


def bfs_cost(x, ev, y):
    n = len(x)
    r = len(ev)
    states = list(itertools.product(range(3), repeat=n))

    def nbrs(u):
        for a in range(3):
            # top disc on peg a = smallest index with u[i]==a
            ia = next((i for i in range(n) if u[i] == a), None)
            if ia is None:
                continue
            for b in range(3):
                if b == a:
                    continue
                ib = next((i for i in range(n) if u[i] == b), None)
                if ib is not None and ib < ia:
                    continue
                v = list(u)
                v[ia] = b
                yield tuple(v)

    def adv(u, i):
        while i < r and sat(u, ev[i]):
            i += 1
        return i

    s0 = (x, adv(x, 0))
    dist = {s0: 0}
    dq = deque([s0])
    while dq:
        u, i = dq.popleft()
        if u == y and i == r:
            return dist[(u, i)]
        for v in nbrs(u):
            st = (v, adv(v, i))
            if st not in dist:
                dist[st] = dist[(u, i)] + 1
                dq.append(st)
    raise RuntimeError


if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
    rng = random.Random(12345)
    bad = 0
    for t in range(N):
        n = rng.randint(0, 6)
        r = rng.randint(0, 5)
        x = tuple(rng.randrange(3) for _ in range(n))
        y = tuple(rng.randrange(3) for _ in range(n))
        if rng.random() < 0.4:
            x = (rng.randrange(3),) * n
        if rng.random() < 0.4:
            y = (rng.randrange(3),) * n
        ev = tuple((rng.randrange(3), rng.choice([0, 0, 0, 1, 2])) for _ in range(r))
        a = cost(x, ev, y)
        b = bfs_cost(x, ev, y)
        if a != b:
            bad += 1
            print('MISMATCH', x, ev, y, a, b)
    print('walk3 self-test: %d instances, %d mismatches' % (N, bad))
