#!/usr/bin/env python3
# extract/build_tables.py -- writes anchors.json (the machine-readable tables of extraction.md).
# The integer tables of the levels 0..M0 are produced with the enumeration of check_extraction.py (not gen.py) and
# pruned by the domination rule; the closed-form constants are copied, as data, from gate3/closed_forms.py (a fit).
# gate3/gen.py is imported only to report whether its tables coincide with the ones built here.
import sys, os, json
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_extraction as ce
from check_extraction import Form, Eng, Step, cls, nd, le, lt, subseq
M0 = 30; K0 = 15; N0 = 6; RMAX = 8
def fs(x): return str(Fr(x))
def cfgstr(a): return ''.join(str(d) for d in (a[0],) * a[2] + a[1])
def prune(lst, eng):
    lst = sorted({(t[0], t[1], t[2]) for t in lst}, key=lambda t: (t[0], len(t[2]), t[1], t[2])); keep = []
    for t in lst:
        if not any(subseq(po2, t[2]) and k2 + eng.cost(a2, (), t[1]) <= t[0] for k2, a2, po2 in keep): keep.append(t)
    return keep
def build_int():
    ie = Eng(False); e0 = ie.cfg(0, (), 0)
    prev = {'F': {(): [(0, e0, ())]}, 'SI': {(): [(0, e0, ())]}, 'SII': {(): [(0, e0, ())]}, 'beta': 0, 'obj': 0}
    out = [prev]
    for m in range(1, M0 + 1):
        lo = max(m - 4, 0); st = Step(m, ie, (nd(0, lo), nd(1, lo)), 2 ** nd(cls(m), m - 1)); T, req, det = st.run(prev)
        cur = {nm: {cd: prune(l, ie) for cd, l in T[nm].items()} for nm in ('F', 'SI', 'SII')}
        cur['beta'] = min(1 + min(max(min(v for v, _ in A), min(v for v, _ in B)) for _, A, B in req), det)
        hi = max(m - 3, 0); cond = tuple((m - i, 1) for i in range(m, hi, -1) if cls(i) == cls(m))
        cur['obj'] = min(kap + ie.cost(a, po, st.tower(cls(m), 1)) for kap, a, po in cur['F'][cond])
        out.append(cur); prev = cur
    return out, ie
def main():
    levels, ie = build_int()
    J = {'M0': M0, 'K0': K0, 'N0': N0, 'RMAX': RMAX, 'levels': [], 'residues': [], 'cases': [], 'beta_cases': [], 'attained': [], 'shape_costs': []}; shapes = {}
    for L in levels:
        d = {'beta': L['beta'], 'obj': L['obj']}
        for nm in ('F', 'SI', 'SII'):
            d[nm] = [[list(map(list, cd)), kap, cfgstr(a), list(map(list, po))] for cd in sorted(L[nm]) for kap, a, po in L[nm][cd]]
        J['levels'].append(d)
    # compare with gen.py (data comparison only)
    sys.path.insert(0, os.path.join(HERE, '..', 'gate3')); import gen, closed_forms
    G = gen.run(M0); same = True
    for m in range(1, M0 + 1):
        for i, nm in enumerate(('F', 'SI', 'SII')):
            mine = {(cd, kap, cfgstr(a), po) for cd, l in levels[m][nm].items() for kap, a, po in l}
            theirs = {(cd, kap, ''.join(map(str, a)), po) for cd, l in G[m][i].items() for kap, a, po in l}
            same = same and mine == theirs
        same = same and levels[m]['beta'] == G[m][3] and levels[m]['obj'] == G[m][4]
    print("integer tables built here for m <= %d coincide with gen.py's:" % M0, same)
    for r in range(6):
        R = {'F': [], 'SI': [], 'SII': []}
        for key, coef in sorted(closed_forms.CF[r].items(), key=repr):
            if key[0] in ('beta', 'obj'): R[key[0]] = [fs(x) for x in coef]; continue
            nm, cond, (top, base), po = key
            R[nm].append([list(map(list, cond)), [fs(x) for x in coef], list(top), base, list(map(list, po))])
        J['residues'].append(R)
    json.dump(J, open(os.path.join(HERE, 'anchors.json'), 'w'))
    # cases: the enumeration of the symbolic step, with the dominating anchor of each term
    Form.K0 = K0; Eng.N0 = N0; Eng.RMAX = RMAX; J2 = ce.load(); res = J2['residues']; info = {}
    for r in range(6):
        m, n, two_mu, sh = ce.sym_setup(r); se = Eng(True)
        prevS = ce.sym_table(res[(r - 1) % 6], m - 1, se, sh); curS = ce.sym_table(res[r], m, se, 0); coll = {}
        cnt, bad = ce.check_level(m, prevS, curS, se, n, two_mu, coll)
        print("residue", r, "terms", cnt, "undominated", len(bad), "beta choice", coll['beta'][2], "tower events max", se.rmax, flush=True)
        rows = []
        for key, seen in coll.items():
            if key in ('beta', 'obj'): continue
            nm, cond = key
            for (kap, a, po), (dm, mult, prov) in seen.items():
                if dm is None: continue
                kap = Form.of(kap); d = Form.of(dm[1])
                rows.append([nm, list(map(list, cond)), [fs(x) for x in kap.key()], list(a[1]), a[0], a[2], list(map(list, po)), dm[0], [fs(x) for x in d.key()]])
        J['cases'].append(rows); info[r] = (coll, curS, prevS, se, m)
        for (x, ev, y), f in se.shape.items(): shapes[(x, ev, y)] = f
        req, det, choice = coll['beta']
        J['beta_cases'].append({'A': [[list(map(list, tau)), i1, i2, [fs(x) for x in Form.of(v).key()]] for tau, A, _ in req for v, (i1, i2) in A],
                                'det': [fs(x) for x in Form.of(det).key()], 'obj': [[fs(x) for x in Form.of(v).key()] for v in coll['obj']]})
        att = []
        for nm in ('F', 'SI', 'SII'):
            for cond in sorted(curS[nm]):
                for idx, (kap, a, po) in enumerate(curS[nm][cond]):
                    pv = [v[2] for kk, v in coll[(nm, cond)].items() if Form.of(kk[0]) == kap and kk[1] == a and kk[2] == po]
                    assert pv, ("anchor not attained", r, nm, cond, idx)
                    pv = pv[0]
                    if pv[0] in ('F2Dir', 'SI1', 'SI2Det'): rec = [pv[0], pv[1], None, None, None]
                    elif pv[0] == 'SIIDet': rec = [pv[0], pv[1], None, None, pv[2]]
                    else: rec = [pv[0], pv[1], pv[2], pv[3], pv[4]]
                    att.append([nm, list(map(list, cond)), idx] + rec)
        J['attained'].append(att)
    J['shape_costs'] = [[list(x), list(map(list, ev)), list(y), [fs(v) for v in f.key()]] for (x, ev, y), f in sorted(shapes.items(), key=repr)]
    json.dump(J, open(os.path.join(HERE, 'anchors.json'), 'w'))
    print("anchors.json written:", os.path.getsize(os.path.join(HERE, 'anchors.json')), "bytes")
    return info
if __name__ == "__main__":
    main()
