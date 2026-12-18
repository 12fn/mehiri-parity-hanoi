import os
# gen.py integers vs closed forms at every level M0..M (all constants, anchors, events), and vs candidates
import sys
sys.path.insert(0, 'g'); sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../scripts')))
import gen, closed_forms
from fit import table
from candidates import abcd
M = int(sys.argv[1]); cur = gen.base(); first_ok = None; bad = []
for m in range(1, M + 1):
    cur = gen.step(m, cur, gen.NumB(m)); tab = table(cur)
    want = {}
    for key, (a, b, c) in closed_forms.CF[m % 6].items(): want[key] = a * 2 ** (m // 2) + b * (m // 2) + c
    same = tab == want
    a_, b_, c_, d_ = abcd(m); cand = cur[3] == b_ and cur[4] == (c_ if m % 2 else d_)
    if not cand: print("CANDIDATE MISMATCH", m)
    if same and first_ok is None: first_ok = m
    if not same and first_ok is not None: bad.append(m)
    if not same: print("level", m, "differs from closed forms (keys equal:", set(tab) == set(want), ")", flush=True)
print("closed forms == gen.py at every level from", first_ok, "to", M, "except", bad)
