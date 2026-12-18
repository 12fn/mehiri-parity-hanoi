# Extra tests (not part of the proof).
#  1. gen.py with the three-peg costs computed by layered BFS (h3walk.brute) instead of the recursion: same output for m <= MB.
#  2. mutation test of cert.py part S: changing one closed-form constant makes the symbolic step fail.
import sys, functools
from fractions import Fraction as Fr
import h3walk, gen
MB = int(sys.argv[1]) if len(sys.argv) > 1 else 11
ref = gen.run(MB)
orig = h3walk.cost
h3walk.cost = functools.lru_cache(None)(lambda x, ev, y: h3walk.brute(x, tuple(ev), y))
alt = gen.run(MB)
h3walk.cost = orig
print(f"1. generator with BFS three-peg costs equals generator with recursive costs for m <= {MB}: {ref == alt}")
import cert, closed_forms
cert.Form.K0 = (cert.M0 + 1) // 2
def stepok(r):
    m = cert.M0 + 6 + r
    try:
        got = cert.symtable(gen.step(m, cert.family(r - 1, m, 1 if m % 2 == 0 else 0), cert.SymB(m)))
    except cert.Incomparable: return False
    want = {key: cert.Form(*coef) for key, coef in closed_forms.CF[r].items()}
    return set(got) == set(want) and all(got[key] == want[key] for key in want)
res = []
for r, key, idx, dv in ((2, ('beta',), 2, 1), (3, ('F', ((0, 1), (2, 1)), ((), 2), ()), 2, -1), (4, ('SII', ((1, 1),), ((), 1), ()), 0, Fr(1, 100))):
    old = closed_forms.CF[r][key]; new = list(old); new[idx] += dv; closed_forms.CF[r][key] = tuple(new)
    res.append((r, key[0], stepok(r), stepok((r + 1) % 6)))
    closed_forms.CF[r][key] = old
print("2. mutations (residue, constant, step into residue passes, step out of residue passes):", res,
      " -- expected: every 'into' entry False (an 'out of' entry may be True if the mutated anchor is not binding at the next level)")
