#!/usr/bin/env python3
# U/mutate.py -- mutation test for check_U.py and check_rigidity.py: every corrupted certificate / weakened rule below must be REJECTED.
# usage: python3 mutate.py        (about 20 minutes)
import sys, os, json, copy, io, contextlib, time
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import check_U as C, check_rigidity as RG
J0 = json.load(open(os.path.join(HERE, 'tables.json')))
def anchor(J, r, nm, cond, idx):
    """the idx-th anchor of profile nm with condition cond in the closed-form table of residue r"""
    lst = [a for a in J['residues'][r][nm] if a[0] == cond]
    return lst[idx]
def addc(a, i, dv): a[1][i] = str(Fr(a[1][i]) + dv)
C11 = [[0, 1], [2, 1]]; C12 = [[0, 1], [2, 2]]; C21 = [[0, 2], [2, 1]]
def m1(J): addc(anchor(J, 0, 'F', C21, 0), 2, 1)                                   # an anchor claims 1 more than is true
def m2(J): addc(anchor(J, 3, 'SI', C11, 0), 0, Fr(1, 4))
def m3(J): J['residues'][2]['beta'][2] = str(Fr(J['residues'][2]['beta'][2]) - 1)  # beta one too small: no longer b_m
def m4(J): J['levels'][17]['F'][0][1] += 1
def m5(J): J['levels'][30]['beta'] -= 1
def m6(J):
    for r in range(6): addc(anchor(J, r, 'F', C11, 0), 2, -1)                      # the tight anchor of F[11] weakened by 1
def m7(J):
    for r in range(6): addc(anchor(J, r, 'SI', C11, 0), 2, -1)                     # second-leg bound weakened by 1
def m8(J):
    for r in range(6):
        for a in J['residues'][r]['SII']: addc(a, 0, -1)                           # every SII anchor weakened by 2^k: the certificate no longer closes
def m9(J):
    for r in range(6): J['residues'][r]['beta'][2] = str(Fr(J['residues'][r]['beta'][2]) + 1); J['residues'][r]['obj'][2] = str(Fr(J['residues'][r]['obj'][2]) + 1)
def m10(J):
    for r in range(6):
        for a in J['residues'][r]['F']:
            if a[0] == C21: addc(a, 0, -1)                                         # every F[21] anchor weakened by 2^k
def k1(J):
    for r in range(6): addc(anchor(J, r, 'F', C21, 0), 2, -1)                      # F[21]#0 weakened by 1: no longer the table of Theorem J, but still a valid weaker table
TESTS = [
    ('M1  residue 0, F[21]#0: constant + 1', m1, [], True),
    ('M2  residue 3, SI[11]#0: coefficient of 2^k + 1/4', m2, [], True),
    ('M3  residue 2, beta: constant - 1', m3, [], True),
    ('M4  integer table of level 17, first F anchor + 1', m4, [], True),
    ('M5  integer table of level 30, beta - 1', m5, [], True),
    ('M6  all residues, F[11]#0: constant - 1 (table check)', m6, [], True),
    ('M7  all residues, SI[11]#0: constant - 1 (U parts only)', m7, ['--skip-tables', '--quick'], True),
    ('M8  all residues, all SII anchors: 2^k-coefficient - 1 (U parts only)', m8, ['--skip-tables', '--quick'], True),
    ('M9  all residues, beta and obj + 1 (U parts only)', m9, ['--skip-tables', '--quick'], True),
    ('M10 all residues, all F[21] anchors: 2^k-coefficient - 1 (U parts only)', m10, ['--skip-tables', '--quick'], True),
    ('M11 rule: no exemption for the branch through X', None, ['--skip-tables', '--quick'], False),
    ('M12 rule: exempt F2Det (two moves of the window disc) instead of F2Dir', None, ['--skip-tables', '--quick'], 'xtag'),
    ('M15 all residues, F[21]#0: constant - 1 (full check)', k1, [], True),
]
# Control, not a mutation that must be rejected: lowering one anchor by 1 leaves a valid (weaker) table of lower bounds, and the
# certificate of the U parts has slack of order 2^(n/2) in every branch not through X, so the U parts alone must still ACCEPT it;
# the tampering is caught by the table parts (M15).  (An earlier version of this file listed this and a similar -2^k weakening of
# F[12]#0 as mutations "to be rejected by the U parts"; they were accepted, correctly, and were replaced by M8, M10, M15.)
CONTROL = ('K1  control: all residues, F[21]#0: constant - 1 (U parts only; harmless weakening)', k1, ['--skip-tables', '--quick'])
def run():
    allok = True; t00 = time.time()
    for name, mut, argv, mode in TESTS:
        J = copy.deepcopy(J0); t0 = time.time(); old = C.XTAG
        if mut: mut(J)
        if mode == 'xtag': C.XTAG = frozenset(['F2Det'])
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            res = C.main(J=J, argv=argv, quiet=True, exempt=(mode is not False))
        C.XTAG = old
        failed = [l.split(':')[0] for l in buf.getvalue().splitlines() if l.rstrip().endswith('FAILED') and not l.startswith(' ')]
        good = (res is False); allok = allok and good
        print(f"{name}: checker {'REJECTS' if not res else 'ACCEPTS'} (failing parts: {', '.join(failed)}) -> {'as expected' if good else 'MUTATION NOT DETECTED'} [{time.time()-t0:.0f}s]", flush=True)
    # rigidity enumerator: it must find the known non-rigid cases, and a weakened legality rule must destroy rigidity
    L, la, lb, js, cnt = RG.shuffles(4, 'b'); g1 = js != [lb]
    L, la, lb, js, cnt = RG.shuffles(5, 'b'); g2 = js != [lb]
    print(f"M13 rigidity enumerator finds the two optimal crossings of (b) at n = 4 and n = 5: {'as expected' if g1 and g2 else 'NOT DETECTED'}")
    src = open(os.path.join(HERE, 'check_rigidity.py')).read()
    old = "return all(p == 1 or mo[p // 2] > d for p in (a, b))"; assert old in src
    ns = {}; exec(compile(src.replace(old, "return all(p == 1 or p == a or mo[p // 2] > d for p in (a, b))"), 'mutant', 'exec'), ns)   # a disc may leave from under a smaller disc of the other class
    g3 = not ns['part_B'](12)[0]
    print(f"M14 rigidity enumerator with a weakened move rule (source peg not checked) no longer certifies rigidity: {'as expected' if g3 else 'NOT DETECTED'}")
    allok = allok and g1 and g2 and g3
    # sanity: the unmutated tables pass the U parts
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf): res = C.main(J=copy.deepcopy(J0), argv=['--skip-tables', '--quick'], quiet=True)
    print(f"M0  unmutated tables, U parts: checker {'ACCEPTS' if res else 'REJECTS'} -> {'as expected' if res else 'UNEXPECTED'}")
    allok = allok and res
    J = copy.deepcopy(J0); CONTROL[1](J); buf = io.StringIO()
    with contextlib.redirect_stdout(buf): res = C.main(J=J, argv=CONTROL[2], quiet=True)
    print(f"{CONTROL[0]}: checker {'ACCEPTS' if res else 'REJECTS'} -> {'as expected (accepted here, rejected by the table parts in M15)' if res else 'UNEXPECTED'}")
    allok = allok and res
    print(f"MUTATION TEST: {'ALL MUTATIONS REJECTED' if allok else 'FAILED'} (15 mutations, 2 controls)   [{time.time()-t00:.0f}s]")
    return allok
if __name__ == "__main__":
    sys.exit(0 if run() else 1)
