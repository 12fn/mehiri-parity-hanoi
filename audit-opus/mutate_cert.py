"""audit-opus: the symbolic step must reject perturbed closed forms (one constant changed by +1 in gamma, or by
+1/7 in alpha) for every anchor of the input family, residue by residue."""
import pickle, random
from fractions import Fraction as Fr
import mysym
from mysym import Form, family, step, SymBackend, table_sym
CF = pickle.load(open('my_closed_forms.pkl', 'rb'))
Form.K0 = 15
tot = caught = 0
for r in range(6):
    m = 36 + r
    for key in sorted(CF[(r - 1) % 6], key=repr):
        if key[0] == 'obj':
            continue
        for dlt in (Form(0, 0, 1), Form(Fr(1, 7), 0, 0), Form(0, 0, -1)):
            cf = dict(CF[(r - 1) % 6]); cf[key] = cf[key] + dlt
            try:
                got = table_sym(step(family(cf, m, 1 if m % 2 == 0 else 0), SymBackend))
                good = set(got) == set(CF[r]) and all(got[kk] == CF[r][kk] for kk in CF[r])
            except mysym.Incomparable:
                good = False
            tot += 1
            caught += (not good)
            if good:
                print('NOT CAUGHT', r, key, dlt)
print('perturbed closed forms rejected: %d / %d' % (caught, tot))
