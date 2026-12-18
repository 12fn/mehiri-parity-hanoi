#!/usr/bin/env python3
"""Independent check of the optimal crossings by plain breadth-first search of the whole state graph (3^n states), no gate
recursion: for each objective, BFS from 0^n and from the target; an optimal crossing is the configuration of the discs < n
at a move of disc n lying on a shortest path.  Compares with the `cross` lines (excess 0) of a cross output file.
usage: python3 bfs_cross.py NMAX CROSSFILE"""
import sys, re
from collections import deque
def neighbours(s, n):
    # s: tuple of positions (0 = N1, 1 = parity peg, 2 = N2), index i-1 for disc i.  physical peg of disc i at position 1: 'O' if i odd else 'E'
    top = {}
    for i in range(n):
        d = i + 1; p = s[i]; peg = p if p != 1 else (3 if d % 2 else 4)
        if peg not in top: top[peg] = d
    out = []
    for peg, d in top.items():
        for q in (0, 1, 2):
            if q == s[d - 1]: continue
            tp = q if q != 1 else (3 if d % 2 else 4)
            if tp in top and top[tp] < d: continue
            t = list(s); t[d - 1] = q; out.append((tuple(t), d))
    return out
def bfs(src, n):
    dist = {src: 0}; dq = deque([src])
    while dq:
        s = dq.popleft(); c = dist[s]
        for t, _ in neighbours(s, n):
            if t not in dist: dist[t] = c + 1; dq.append(t)
    return dist
NMAX = int(sys.argv[1]); ref = {}
for line in open(sys.argv[2]):
    m = re.match(r"\s+cross n=(\d+) ([bcd]) z=(\d+) d1=(\d+) d2=(\d+) excess=0", line)
    if m: ref.setdefault((int(m.group(1)), m.group(2)), set()).add(m.group(3))
ok = True
for n in range(2, NMAX + 1):
    src = (0,) * n; ds = bfs(src, n)
    tg = {'a': (2,) * n, 'b': (1,) * n, 'c': tuple(1 if i % 2 else 2 for i in range(1, n + 1)), 'd': tuple(2 if i % 2 else 1 for i in range(1, n + 1))}
    for o in 'abcd':
        dt = bfs(tg[o], n); opt = ds[tg[o]]; cr = set(); nmoves = set()
        for s, c in ds.items():
            if c + dt[s] != opt: continue
            for t, d in neighbours(s, n):
                if d == n and ds.get(t) == c + 1 and c + 1 + dt[t] == opt:
                    cr.add(''.join(map(str, s[:n - 1][::-1]))); nmoves.add((s[n - 1], t[n - 1]))
        line = f"n={n} {o}: optimum {opt}, moves of disc n on shortest paths {sorted(nmoves)}, optimal crossings {sorted(cr)}"
        if (n, o) in ref:
            good = cr == ref[(n, o)]; ok = ok and good; line += "  [= cross.c: %s]" % good
        else:
            good = len(nmoves) == 1 and len(cr) == 1 and set(cr.pop()) <= {'1'}; ok = ok and good; line += "  [single crossing at sep: %s]" % good
        print(line, flush=True)
print("BFS CHECK:", "OK" if ok else "FAIL")
