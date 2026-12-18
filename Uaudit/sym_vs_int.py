#!/usr/bin/env python3
import os
"""Audit script: does the symbolic run of U/check_U.py (one representative per residue of n mod 6) describe the integer
runs at the other levels of the same residue?  For each residue r and each objective, collect the SET of excesses
V - optimum (exempt value included) in symbolic mode, evaluate every form at k = n // 2 for n = 36+r, 42+r, ..., and compare
with the set of excesses of the integer run at that n.  Also compares the multiset of exemption flags.
usage: python3 -B sym_vs_int.py
"""
import sys, json
sys.dont_write_bytecode = True
UDIR = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../U'))
sys.path.insert(0, UDIR)
import check_U as C

J = json.load(open(UDIR + '/tables.json')); C.Eng.N0 = J['N0']; C.Eng.RMAX = C.RMAX_U; C.Form.K0 = J['K0']

def excess_cd(ctx, n):
    prevF = C.lift(ctx, C.full_F_terms(ctx, n - 1), n)
    terms, st = C.F1_terms(ctx, n, prevF, True); eng = ctx.eng(n); obj = ctx.table(n, n)['obj']; T1 = st.tower(C.cls(n), 1)
    out = []
    for cond, lst in terms.items():
        for kap, a, po, prov in lst:
            out.append((kap + eng.cost(a, po, T1) - obj, C.is_X(prov)))
    return out

def excess_b(ctx, n):
    m = n - 1
    prevF = C.lift(ctx, C.full_F_terms(ctx, m - 1), m)
    terms, st = C.F1_terms(ctx, m, prevF, False); eng = ctx.eng(n); tabm = ctx.table(m, n); beta = ctx.table(n, n)['beta']
    out = []
    for cond, lst in terms.items():
        for kap, a, po, prov in lst:
            kap2, a2 = ctx.conv(kap, a, n)
            for k2, b2, p2 in tabm['SI'][cond]:
                out.append((1 + kap2 + k2 + eng.cost(a2, po + ((0, 0),) + p2[::-1], b2) - beta, C.is_X(prov)))
    for cond, lst in tabm['F'].items():
        if cond[0] != (0, 2): continue
        for k1, a1, p1 in lst:
            for k2, b2, p2 in tabm['SI'][cond]:
                out.append((1 + k1 + k2 + eng.cost(a1, p1 + ((0, 0),) + p2[::-1], b2) - beta, False))
    out.append((tabm['beta'] + ctx.two_mu(n) + ctx.two_mu(n) - beta, False))
    return out

ok = True
for nm, fn in (('(c)/(d)', excess_cd), ('(b)', excess_b)):
    for r in range(6):
        sctx = C.SymCtx(J); S = fn(sctx, 36 + r)
        for n in range(36 + r, 61, 6):
            k = n // 2
            Sset = {(int(C.Form.of(d).at(k)), x) for d, x in S}
            I = fn(C.IntCtx(J), n); Iset = {(d, x) for d, x in I}
            same = Sset == Iset
            mn_s = min(d for d, x in Sset if not (x and d == 0)); mn_i = min(d for d, x in Iset if not (x and d == 0))
            ok = ok and same
            print(f"{nm} n={n} (r={r}): sym values {len(Sset)}, int values {len(Iset)}, sets equal: {same}; "
                  f"min non-exempt excess sym {mn_s}, int {mn_i}; exempt zero present: {(0, True) in Iset}", flush=True)
print("SYM VS INT:", "ALL OK" if ok else "DIFFERENCES")
