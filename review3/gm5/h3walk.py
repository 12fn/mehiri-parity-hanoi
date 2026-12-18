# Exact constrained walks in the classical three-peg Tower of Hanoi graph H3_n.
#   cost(x, ev, y) = length of a shortest walk from x to y (tuples of digits, index 0 = smallest disc) that visits,
#   in this order, states u_1, ..., u_r such that, for ev[i] = (p, h), no disc among the h SMALLEST discs of u_i is on peg p
#   ("scoped event"; h >= n means peg p is empty).
# Equivalently  min over such u_i of  d3(x,u_1) + d3(u_1,u_2) + ... + d3(u_r,y).   cost(x,(),y) = d3(x,y).
# Recursion on the largest disc D: D makes a walk on the pegs; each move d -> d2 of D needs the smaller discs to be
# the tower on the third peg; an event E_p can be realised only while D is not on p, and then the smaller discs must
# have peg p empty.  Shortest path (Dijkstra) over the states (peg of D, number of events done, last tower of the smaller discs).
import functools, heapq, sys
sys.setrecursionlimit(1000000)
INF = float("inf")        # (a finite sentinel 10**18 silently broke the solver for m >= 123: values exceed it)
def norm(ev):
    out = []
    for e in ev:
        if not out or out[-1] != e: out.append(e)
    return tuple(out)
def cost(x, ev, y):
    n = len(x)
    ev = list(norm((p, min(h, n)) for p, h in ev))
    while ev and ev[0][0] not in x[:ev[0][1]]: ev.pop(0)      # first event already true in x
    while ev and ev[-1][0] not in y[:ev[-1][1]]: ev.pop()     # last event true in y
    return _cost(x, tuple(ev), y)
@functools.lru_cache(None)
def _cost(x, ev, y):
    n = len(x)
    if n == 0: return 0
    if not ev and x == y: return 0
    p = x[-1]; q = y[-1]; xs = x[:-1]; ys = y[:-1]; r = len(ev)
    tw = [(l,) * (n - 1) for l in range(3)]
    best = INF
    dist = {(p, 0, -1): 0}; heap = [(0, p, 0, -1)]
    while heap:
        c, d, i, s = heapq.heappop(heap)
        if c > dist.get((d, i, s), INF): continue
        if c >= best: break
        src = xs if s < 0 else tw[s]
        if d == q and all(not (e[0] == d and e[1] >= n) for e in ev[i:]):
            v = c + cost(src, ev[i:], ys)
            if v < best: best = v
        for i2 in range(i, r + 1):
            if i2 > i and ev[i2 - 1][0] == d and ev[i2 - 1][1] >= n: break
            for d2 in range(3):
                if d2 == d: continue
                l = 3 - d - d2
                c2 = c + cost(src, ev[i:i2], tw[l]) + 1
                if c2 < best and c2 < dist.get((d2, i2, l), INF):
                    dist[(d2, i2, l)] = c2; heapq.heappush(heap, (c2, d2, i2, l))
    return best
def d3(x, y): return cost(x, (), y)

# ---------- brute-force check (0-1 BFS on the layered graph) ----------
def brute(x, ev, y):
    from collections import deque
    n = len(x); r = len(ev)
    def nbrs(s):
        top = {}
        for i in range(n): top.setdefault(s[i], i)
        for pg, i in top.items():
            for g in range(3):
                if g != pg and not (g in top and top[g] < i):
                    t = list(s); t[i] = g; yield tuple(t)
    dist = {(x, 0): 0}; dq = deque([(x, 0)])
    while dq:
        s, i = dq.popleft(); c = dist[(s, i)]
        if s == y and i == r: return c
        if i < r and ev[i][0] not in s[:ev[i][1]]:
            if dist.get((s, i + 1), INF) > c: dist[(s, i + 1)] = c; dq.appendleft((s, i + 1))
        for t in nbrs(s):
            if dist.get((t, i), INF) > c + 1: dist[(t, i)] = c + 1; dq.append((t, i))
    return INF
if __name__ == "__main__":
    import random
    random.seed(1); N = int(sys.argv[1]) if len(sys.argv) > 1 else 3000; bad = 0
    for it in range(N):
        n = random.randint(1, 6); r = random.randint(0, 4)
        x = tuple(random.randint(0, 2) for _ in range(n)); y = tuple(random.randint(0, 2) for _ in range(n))
        if random.random() < .4: x = (random.randint(0, 2),) * n
        if random.random() < .4: y = (random.randint(0, 2),) * n
        ev = tuple((random.randint(0, 2), random.randint(1, n) if random.random() < .5 else n) for _ in range(r))
        a = cost(x, ev, y); b = brute(x, ev, y)
        if a != b: bad += 1; print("MISMATCH", x, ev, y, a, b)
    print(f"h3walk: {N} random instances (n<=6, <=4 events) against layered BFS: {bad} mismatches")
