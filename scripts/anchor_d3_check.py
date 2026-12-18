#!/usr/bin/env python3
"""Sanity check (not part of the proof) of the elementary 3-peg Hanoi inequalities used in proof.md Section 10:
distances between the configurations Tj@q (f-1 smaller discs on peg j, largest on peg q) and towers, by BFS for f <= 8."""
import itertools, collections
def bfs(f, src):
    def nb(s):
        top = {}
        for i, p in enumerate(s):
            if p not in top: top[p] = i
        for p, i in top.items():
            for q in range(3):
                if q != p and (q not in top or top[q] > i):
                    yield s[:i] + (q,) + s[i + 1:]
    d = {src: 0}; dq = collections.deque([src])
    while dq:
        s = dq.popleft()
        for t in nb(s):
            if t not in d: d[t] = d[s] + 1; dq.append(t)
    return d
A = lambda f, j, q: (j,) * (f - 1) + (q,)
mir = lambda a: tuple(2 - v for v in a)
for f in range(1, 9):
    X = 2 ** (f - 1)
    names = {'U': A(f, 2, 1), 'W': A(f, 1, 2), 'Y': A(f, 0, 2), 'Z': A(f, 0, 1)}
    D = {k: bfs(f, v) for k, v in names.items()}
    T = lambda j: (j,) * f
    to2 = {'U': 2 * X - 1, 'W': X - 1, 'Y': X - 1, 'Z': X}; to1 = {'U': X - 1, 'W': 2 * X - 1, 'Y': X, 'Z': X - 1}
    for k in names:
        assert D[k][T(2)] == to2[k] and D[k][T(1)] == to1[k], (f, k)
    lb = {('U', 'Z'): 0, ('U', 'Y'): 1, ('U', 'U'): X - 1, ('U', 'W'): X, ('W', 'W'): 1, ('W', 'Y'): X, ('W', 'Z'): X, ('Y', 'Y'): X, ('Y', 'Z'): X, ('Z', 'Z'): X - 1}
    for (a, b), v in lb.items():
        assert D[a][mir(names[b])] >= v, (f, a, b, D[a][mir(names[b])], v)
    # every w in {0,1}^f is at distance >= 2^(f-1) from the tower on peg 2
    d2 = bfs(f, T(2))
    assert min(d2[w] for w in itertools.product((0, 1), repeat=f)) == X
print("3-peg inequalities of Section 10 confirmed by BFS for f <= 8")
