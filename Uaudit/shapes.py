#!/usr/bin/env python3
import os
"""Audit script: largest number of explicit discs on top of a tower in the configurations met by the symbolic engine
in the U parts (Lemma E6(1) of the extraction speaks of towers with at most two larger discs on top)."""
import sys, json
sys.dont_write_bytecode = True
UDIR = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../U'))
sys.path.insert(0, UDIR)
import check_U as C
J = json.load(open(UDIR + '/tables.json')); C.Eng.N0 = J['N0']; C.Eng.RMAX = C.RMAX_U; C.Form.K0 = J['K0']
for r in range(6):
    for nm, fn in (('UB', C.check_b), ('UCD', C.check_cd)):
        ctx = C.SymCtx(J); ok, st = fn(ctx, 36 + r)
        tops = max((max(len(k[0][1]), len(k[2][1])) for e in ctx.engs.values() for k in e.memo), default=0)
        tabtops = max(len(a[1]) for L in (36 + r - 3, 36 + r - 2, 36 + r - 1, 36 + r) for nm2, P in C.sym_table(J['residues'][L % 6], L, C.Eng(True), 0).items() if nm2 in ('F', 'SI', 'SII') for l in P.values() for _, a, _ in l)
        print(f"r={r} {nm}: ok={ok}; max discs on top of a tower in cost() calls: {tops}; in the tables: {tabtops}")
