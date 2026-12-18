#!/usr/bin/env python3
# extract/mutate.py -- sensitivity test of check_extraction.py (not part of the proof): every closed-form constant of
# every residue is raised by 1 in turn; part S for that residue (the constant as OUTPUT of the step) must then fail.
import sys, os, copy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_extraction as ce
from fractions import Fraction as Fr
J = ce.load(); ce.Form.K0 = J['K0']; ce.Eng.N0 = J['N0']; ce.Eng.RMAX = J['RMAX']; res = J['residues']; tot = caught = 0
for r in range(6):
    m, n, two_mu, sh = ce.sym_setup(r)
    for nm in ('F', 'SI', 'SII', 'beta', 'obj'):
        for i in range(len(res[r][nm]) if nm in ('F', 'SI', 'SII') else 1):
            R = copy.deepcopy(res[r])
            if nm in ('beta', 'obj'): R[nm][2] = str(Fr(R[nm][2]) + 1)
            else: R[nm][i][1][2] = str(Fr(R[nm][i][1][2]) + 1)
            se = ce.Eng(True)
            cnt, bad = ce.check_level(m, ce.sym_table(res[(r - 1) % 6], m - 1, se, sh), ce.sym_table(R, m, se, 0), se, n, two_mu)
            tot += 1; caught += bool(bad)
            if not bad: print("NOT CAUGHT: residue", r, nm, i, res[r][nm][i] if nm in ('F', 'SI', 'SII') else '')
    print(f"residue {r}: {caught}/{tot} mutations rejected so far", flush=True)
print(f"mutation test: {caught} of {tot} constants raised by 1 are rejected by part S")
