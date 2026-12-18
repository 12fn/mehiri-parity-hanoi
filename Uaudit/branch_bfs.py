#!/usr/bin/env python3
import os
"""Audit script (independent of the U/ engine for the TRUE side).

For small n, for each branch of U/proof.md Section 3.1, compute
  TRUE  = min length of a path 0^n -> target in H_n whose largest discs move exactly in that branch's pattern
          (plain BFS on (state, pattern progress); own move rule, written from the main file's Lemma 2.1), and
  BOUND = smallest composite value V of that branch as enumerated by U/check_U.py's engine (IntCtx).
Soundness of Proposition 3.1 requires BOUND <= TRUE for every branch.  (U) additionally needs TRUE > opt for every
non-X branch; the certificate needs BOUND > opt there.

usage: python3 -B branch_bfs.py NMIN NMAX
"""
import sys, json, time
from collections import deque
sys.dont_write_bytecode = True
UDIR = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../U'))
sys.path.insert(0, UDIR)
import check_U as C

# ------------------------------------------------------------ independent side: H_n and constrained BFS
def phys(i, a):
    return ('N1',) if a == 0 else ('N2',) if a == 2 else ('P', i % 2)

def moves(x, n):
    occ = {}
    for j in range(1, n + 1):           # smallest disc on each physical peg
        p = phys(j, x[j - 1])
        if p not in occ: occ[p] = j
    for i in range(1, n + 1):
        a = x[i - 1]; pa = phys(i, a)
        if occ[pa] != i: continue       # a smaller disc lies on i's peg
        for b in (0, 1, 2):
            if b == a: continue
            pb = phys(i, b)
            if occ.get(pb, n + 1) < i: continue
            yield i, a, b

def constrained_bfs(n, target, pats):
    """pats: dict disc -> (pattern of positions incl. start 0, trigger disc or None).
    Moves of a constrained disc made before the first move of its trigger must follow the pattern; at the first move of
    the trigger the pattern must be complete; a disc with trigger None must follow its pattern for the whole path and
    complete it.  Returns the shortest length or None."""
    ds = sorted(pats)
    start = ((0,) * n, tuple(0 for _ in ds))
    idx = {d: k for k, d in enumerate(ds)}
    def fired(prog, d):
        t = pats[d][1]
        return t is not None and prog[idx[t]] > 0
    dist = {start: 0}; q = deque([start])
    while q:
        st = q.popleft(); x, prog = st; dx = dist[st]
        if x == target and all(fired(prog, d) or prog[idx[d]] == len(pats[d][0]) - 1 for d in ds):
            return dx
        for i, a, b in moves(x, n):
            prog2 = list(prog); ok = True
            if i in pats and not fired(prog, i):
                pat = pats[i][0]; k = prog[idx[i]]
                if k + 1 >= len(pat) or pat[k + 1] != b: ok = False
                else: prog2[idx[i]] = k + 1
            if ok:   # i is a trigger: patterns triggered by i must be complete at i's first move
                for d in ds:
                    if pats[d][1] == i and not fired(prog, d) and prog[idx[d]] != len(pats[d][0]) - 1:
                        ok = False
            if not ok: continue
            y = x[:i - 1] + (b,) + x[i:]; st2 = (y, tuple(prog2))
            if st2 not in dist: dist[st2] = dx + 1; q.append(st2)
    return None

# ------------------------------------------------------------ engine side: branch minima of the composite values
J = json.load(open(UDIR + '/tables.json')); C.Eng.N0 = J['N0']; C.Eng.RMAX = C.RMAX_U; C.Form.K0 = J['K0']
TAG = {'F2Dir': 'alpha[0,2]', 'F2Det': 'beta[0,1,2]', 'F1Dir': 'gamma[0,1]', 'F1Det': 'delta[0,2,1]'}

def bounds_cd(n):
    ctx = C.IntCtx(J)
    prevF = C.lift(ctx, C.full_F_terms(ctx, n - 1), n)
    terms, st = C.F1_terms(ctx, n, prevF, True); eng = ctx.eng(n); obj = ctx.table(n, n)['obj']; T1 = st.tower(C.cls(n), 1)
    best = {}
    for cond, lst in terms.items():
        for kap, a, po, prov in lst:
            V = kap + eng.cost(a, po, T1)
            keys = ['n twice'] if prov[0] == 'F1Det' else ['n once; n-1 ' + TAG[t] for t in prov[1]]
            for kk in keys: best[kk] = min(best.get(kk, 10 ** 18), V)
    return obj, best

def bounds_b(n):
    ctx = C.IntCtx(J); m = n - 1
    prevF = C.lift(ctx, C.full_F_terms(ctx, m - 1), m)
    terms, st = C.F1_terms(ctx, m, prevF, False); eng = ctx.eng(n); tabm = ctx.table(m, n); beta = ctx.table(n, n)['beta']
    best = {}
    def put(kk, V): best[kk] = min(best.get(kk, 10 ** 18), V)
    for cond, lst in terms.items():
        for kap, a, po, prov in lst:
            for k2, a2, p2 in tabm['SI'][cond]:
                V = 1 + kap + k2 + eng.cost(a, po + ((0, 0),) + p2[::-1], a2)
                if prov[0] == 'F1Det': put('n once, z=1, n-1 twice', V)
                else:
                    for t in prov[1]: put('n once, z=1, n-1 once, n-2 ' + TAG[t], V)
    for cond, lst in tabm['F'].items():
        if cond[0] != (0, 2): continue
        for k1, a1, p1 in lst:
            for k2, a2, p2 in tabm['SI'][cond]:
                put('n once, z=2', 1 + k1 + k2 + eng.cost(a1, p1 + ((0, 0),) + p2[::-1], a2))
    put('n twice', tabm['beta'] + 2 * ctx.two_mu(n))
    return beta, best

PAT = {'alpha[0,2]': [0, 2], 'beta[0,1,2]': [0, 1, 2], 'gamma[0,1]': [0, 1], 'delta[0,2,1]': [0, 2, 1]}

def main():
    lo, hi = int(sys.argv[1]), int(sys.argv[2]); allok = True
    for n in range(lo, hi + 1):
        t0 = time.time()
        # ---- (c) n odd / (d) n even: target t_n (class of n on parity peg, other class on N2)
        tgt = tuple(1 if i % 2 == n % 2 else 2 for i in range(1, n + 1))
        obj, best = bounds_cd(n)
        true = {'n twice': constrained_bfs(n, tgt, {n: ([0, 2, 1], None)})}
        for nm, p in PAT.items():
            true['n once; n-1 ' + nm] = constrained_bfs(n, tgt, {n: ([0, 1], None), n - 1: (p, n)})
        opt = min(v for v in true.values() if v is not None)
        print(f"n={n} ({'c' if n % 2 else 'd'}): obj_n = {obj}, true optimum = {opt}")
        for kk in sorted(true):
            B = best.get(kk); T = true[kk]
            sound = B is None or T is None or B <= T
            strict = 'X' if kk.endswith('alpha[0,2]') else (B is not None and B > obj)
            allok = allok and sound and obj == opt and (strict is True or strict == 'X')
            print(f"   {kk:32s} bound {B}  true {T}  bound<=true: {sound}  bound>opt: {strict}")
        # ---- (b): target sep_n
        tgt = (1,) * n
        beta, best = bounds_b(n)
        true = {'n twice': constrained_bfs(n, tgt, {n: ([0, 2, 1], None)}),
                'n once, z=2': min(x for x in (constrained_bfs(n, tgt, {n: ([0, 1], None), n - 1: (p, n)}) for p in ([0, 2], [0, 1, 2])) if x is not None),
                'n once, z=1, n-1 twice': constrained_bfs(n, tgt, {n: ([0, 1], None), n - 1: ([0, 2, 1], n)})}
        for nm, p in PAT.items():
            true['n once, z=1, n-1 once, n-2 ' + nm] = constrained_bfs(n, tgt, {n: ([0, 1], None), n - 1: ([0, 1], n), n - 2: (p, n - 1)})
        opt = min(v for v in true.values() if v is not None)
        print(f"n={n} (b): beta_n = {beta}, true optimum = {opt}")
        for kk in sorted(true):
            B = best.get(kk); T = true[kk]
            sound = B is None or T is None or B <= T
            strict = 'X' if kk.endswith('alpha[0,2]') else (B is not None and B > beta)
            allok = allok and sound and beta == opt and (strict is True or strict == 'X')
            print(f"   {kk:40s} bound {B}  true {T}  bound<=true: {sound}  bound>opt: {strict}")
        print(f"   [{time.time() - t0:.0f}s]", flush=True)
    print("BRANCH BFS:", "ALL OK" if allok else "FAILED")

if __name__ == '__main__':
    main()
