#!/usr/bin/env python3
# U/check_U.py -- standalone checker for U/proof.md (statement (U): uniqueness of the optimal crossing; Mehiri, Conjecture 4).
# Standard library only, exact arithmetic (int / fractions.Fraction).  Imports nothing from the other directories.
# Input: U/tables.json (the lower-bound tables of Theorem J: integer tables for levels <= 30, closed forms per residue mod 6).
#
# PART 1 of this file (classes Form, Eng, Step and the table helpers) is COPIED from ../extract/check_extraction.py
# (sha256 f0a4c1da...9df98d, lines 23-284 and 317-391), unchanged except: Eng.RMAX is set by this file, and the unused
# functions tup/derive/case_key are omitted.  It implements Sections 2-6 of ../extract/extraction.md (Lemmas E1, E2, the
# recursion E, the completion rule, the branches (B1)-(B9)).  PART 2 is new and implements Sections 3-4 of U/proof.md.
import sys, os, json, itertools, time
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))

# ====================================================================== PART 1 (copied) =====================================
# ------------------------------------------------------------------ numbers: ints, or forms a*2^k + b*k + c
class Incomparable(Exception): pass
class Form:
    """a*2^k + b*k + c as a function of the integer k >= Form.K0.  sign() is decided for ALL k >= K0 (Lemma E5) or raises."""
    K0 = None
    __slots__ = ('a', 'b', 'c')
    def __init__(s, a, b=0, c=0): s.a = Fr(a); s.b = Fr(b); s.c = Fr(c)
    @staticmethod
    def of(x): return x if isinstance(x, Form) else Form(0, 0, x)
    def __add__(s, o): o = Form.of(o); return Form(s.a + o.a, s.b + o.b, s.c + o.c)
    __radd__ = __add__
    def __sub__(s, o): o = Form.of(o); return Form(s.a - o.a, s.b - o.b, s.c - o.c)
    def key(s): return (s.a, s.b, s.c)
    def __eq__(s, o): return s.key() == Form.of(o).key()
    def __hash__(s): return hash(s.key())
    def at(s, k): return s.a * 2 ** k + s.b * k + s.c
    def sign(s):
        if s.key() == (0, 0, 0): return 0
        K = Form.K0
        for sg in (1, -1):
            a, b, c = sg * s.a, sg * s.b, sg * s.c
            # f(K) > 0 and f(k+1) - f(k) = a*2^k + b >= a*2^K + b >= 0 for k >= K (needs a >= 0)
            if a >= 0 and a * 2 ** K + b >= 0 and a * 2 ** K + b * K + c > 0: return sg
        raise Incomparable(repr(s))
    def __repr__(s): return f"({s.a})*2^k+({s.b})*k+({s.c})"
def lt(x, y):
    if isinstance(x, Form) or isinstance(y, Form): return (Form.of(y) - x).sign() > 0
    return x < y
def le(x, y):
    """x <= y, certified; an undecidable comparison of forms counts as False"""
    if isinstance(x, Form) or isinstance(y, Form):
        try: return (Form.of(y) - x).sign() >= 0
        except Incomparable: return False
    return x <= y
def shifted(coef, s):
    """the form coef in the variable k' = k - s, rewritten in k"""
    a, b, c = coef
    return Form(Fr(a) / 2 ** s, b, Fr(c) - Fr(b) * s)

# ------------------------------------------------------------------ constrained three-peg walks (Section 2, 3)
def norm(ev):
    out = []
    for e in ev:
        if not out or out[-1] != e: out.append(e)
    return tuple(out)
class Eng:
    """cost(x, ev, y) by the recursion of Lemma E1 (= Lemma G3.1).  A configuration is (base, top, th): a tower of
    `th` discs on peg `base` with the larger discs top[0] < top[1] < ... on the pegs listed.  sym=False: th is the
    number of discs.  sym=True: the tower has k + th discs, k >= Form.K0 a variable, and costs are Forms; towers with
    events 'peg empty' are then evaluated by the formula of Lemma E2 (which part T proves)."""
    N0 = 6; RMAX = 8
    def __init__(s, sym): s.sym = sym; s.memo = {}; s.rmax = 0; s.shape = {}; s.minth = 0; s.dcalls = 0
    def cfg(s, base, top, th):
        top = tuple(top)
        while True:
            if not s.sym and th == 0 and top: base = top[0]
            if top and top[0] == base: top = top[1:]; th += 1; continue
            break
        if not s.sym and th == 0: base = 0
        return (base, top, th)
    def total(s, x): return x[2] + len(x[1])
    def peel(s, x):
        base, top, th = x
        return (top[-1], s.cfg(base, top[:-1], th)) if top else (base, s.cfg(base, (), th - 1))
    def sat(s, x, e):
        p, dl = e; base, top, th = x
        rem = max(dl - len(top), 0)                       # tower discs out of the scope of the event
        if s.sym:
            assert rem <= 4 and Form.K0 + th - rem >= 1  # the tower is taller than the part out of scope
            tin = True
        else: tin = th - rem > 0
        return not (tin and base == p) and p not in top[:max(len(top) - dl, 0)]
    def tower(s, a, pegs, b, th):
        """Lemma E2: n = k + th >= N0 discs"""
        assert Form.K0 + th >= s.N0, "tower too small for Lemma E2"
        r = len(pegs); s.rmax = max(s.rmax, r); s.minth = min(s.minth, th)
        if r == 0: assert a != b; return Form(Fr(2) ** th, 0, -1)
        assert r <= s.RMAX and a in (0, 2) and all(pegs[i] == (a if i % 2 == 0 else 2 - a) for i in range(r)) and b == pegs[-1]
        return Form(Fr(2) ** th, 0, r - 1)
    def cost(s, x, ev, y, force=False):
        assert s.total(x) == s.total(y)
        ev = list(norm(ev))
        while ev and s.sat(x, ev[0]): ev.pop(0)           # (W4)
        while ev and s.sat(y, ev[-1]): ev.pop()
        ev = tuple(ev)
        if any(dl > 0 for _, dl in ev): s.dcalls += 1     # (never happens in the whole check: see part S)
        if not s.sym and s.total(x) == 0: return 0
        if not ev and x == y: return 0
        key = (x, ev, y)
        if not force:
            if s.sym and not x[1] and not y[1] and all(dl == 0 for _, dl in ev):
                return s.tower(x[0], tuple(p for p, _ in ev), y[0], x[2])
            if key in s.memo: return s.memo[key]
        p, xs = s.peel(x); q, ys = s.peel(y); r = len(ev)
        evs = tuple((pp, max(dl - 1, 0)) for pp, dl in ev); blk = [dl == 0 for _, dl in ev]
        tw = [s.cfg(l, (), s.total(x) - 1) for l in range(3)]
        dist = {(p, 0, -1): 0}; changed = True
        while changed:                                    # shortest paths in the graph of Lemma E1 (label correcting)
            changed = False
            for (d, i, t), c in list(dist.items()):
                src = xs if t < 0 else tw[t]
                for i2 in range(i, r + 1):
                    if i2 > i and ev[i2 - 1][0] == d and blk[i2 - 1]: break
                    for d2 in range(3):
                        if d2 == d: continue
                        l = 3 - d - d2; c2 = c + s.cost(src, evs[i:i2], tw[l]) + 1; old = dist.get((d2, i2, l))
                        if old is None or lt(c2, old): dist[(d2, i2, l)] = c2; changed = True
        best = None
        for (d, i, t), c in dist.items():
            if d == q and not any(ev[j][0] == d and blk[j] for j in range(i, r)):
                v = c + s.cost(xs if t < 0 else tw[t], evs[i:], ys)
                if best is None or lt(v, best): best = v
        assert best is not None
        if not force:
            s.memo[key] = best
            if s.sym: s.shape[key] = best
        return best

# ------------------------------------------------------------------ the step (Sections 4-6)
def cls(i): return i % 2
def nd(X, l): return (l + 1) // 2 if X == 1 else l // 2       # number of discs of class X among 1..l
SEP = ('s',)
def descs(level, X, j, lo):
    """the nodes of G_level(X, j): class X = tower on j; free digits (in {j,1}) of the discs lo < i <= level explicit"""
    free = [i for i in range(level, lo, -1) if cls(i) != X]
    return [('g', X, j, tuple(zip(free, ch))) for ch in itertools.product((j, 1), repeat=len(free))]
def digit(N, i):
    if N[0] == 's': return 1
    if cls(i) == N[1]: return N[2]
    return dict(N[3])[i]
def tok(N, X):
    """token of the node N in class X: tower token ('c', (), j, j, ()) or event token ('o', (peg 2-j empty,))"""
    if N[0] == 's': return ('c', (), 1, 1, ())
    if N[1] == X: return ('c', (), N[2], N[2], ())
    return ('o', ((2 - N[2], 0),))
EMPTY = ('o', ())
def striptail(ev):
    ev = list(norm(ev))
    while ev and ev[-1][0] == 0: ev.pop()                 # the targets have free digits in {1,2}: 'peg 0 empty' holds there
    return tuple(ev)
def subseq(u, v):
    it = iter(v)
    return all(e in it for e in u)
class Step:
    """One level m of the step.  n = (n_0, n_1): numbers of discs <= lo of the two classes; two_mu = 2^mu."""
    def __init__(s, m, eng, n, two_mu):
        s.m = m; s.lo = max(m - 4, 0); s.eng = eng; s.n = n; s.two_mu = two_mu; s.memo = {}
    def tower(s, X, j): return s.eng.cfg(j, (), s.n[X])
    def cat(s, X, s1, s2):
        """concatenate two summaries of class-X token chains; returns (summary, cost between two towers that meet)"""
        if s1[0] == 'o':
            if s2[0] == 'o': return ('o', norm(s1[1] + s2[1])), 0
            return ('c', norm(s1[1] + s2[1]), s2[2], s2[3], s2[4]), 0
        if s2[0] == 'o': return ('c', s1[1], s1[2], s1[3], norm(s1[4] + s2[1])), 0
        return ('c', s1[1], s1[2], s2[3], s2[4]), s.eng.cost(s.tower(X, s1[3]), s1[4] + s2[1], s.tower(X, s2[2]))
    def gate(s, kk, a, b):
        """Gamma_kk(a, b) (Corollary 2.2), as nodes of level kk - 1"""
        if {a, b} == {0, 2}: return [SEP]
        return descs(kk - 1, cls(kk), 2 - (a if b == 1 else b), s.lo)
    def expand(s, X, Y, kk):
        """E(X, Y, kk) of Section 4: {(summary class 0, summary class 1): (smallest constant, one itinerary)}"""
        key = (X, Y, kk)
        if key in s.memo: return s.memo[key]
        if kk == s.lo: res = {(EMPTY, EMPTY): (0, ())}
        else:
            p = digit(X, kk); q = digit(Y, kk)
            if p == q: res = s.expand(X, Y, kk - 1)
            else:
                res = {}; r = 3 - p - q
                def put(tab, add):
                    for kk2, (v, it) in tab.items():
                        old = res.get(kk2)
                        if old is None or lt(v + add, old[0]): res[kk2] = (v + add, it)
                for U in s.gate(kk, p, q): put(s.chain([X, U, Y], kk - 1, [(kk, p, q, U)]), 1)
                for U1 in s.gate(kk, p, r):
                    for U2 in s.gate(kk, r, q): put(s.chain([X, U1, U2, Y], kk - 1, [(kk, p, r, U1), (kk, r, q, U2)]), 2)
        s.memo[key] = res
        return res
    def chain(s, nodes, kk, marks):
        cur = s.expand(nodes[0], nodes[1], kk)
        for idx in range(1, len(nodes) - 1):
            U = nodes[idx]; nxt = s.expand(U, nodes[idx + 1], kk); t0 = tok(U, 0); t1 = tok(U, 1); new = {}
            for (a0, a1), (c1, it1) in cur.items():
                b0, ad0 = s.cat(0, a0, t0); b1, ad1 = s.cat(1, a1, t1)
                for (e0, e1), (c2, it2) in nxt.items():
                    f0, x0 = s.cat(0, b0, e0); f1, x1 = s.cat(1, b1, e1)
                    v = c1 + c2 + ad0 + ad1 + x0 + x1; old = new.get((f0, f1))
                    if old is None or lt(v, old[0]): new[(f0, f1)] = (v, it1 + (marks[idx - 1],) + it2)
            cur = new
        return cur
    def finish(s, E, w, zend, anchors, Xa, Xv, C0, tag):
        """completion rule.  first leg >= kappa + cost(a, po, w_low) (class Xa); second legs E.  Yields terms
        (constant, new anchor (cfg, events) or None, provenance)."""
        red = {}
        for (s0, s1), (c, it) in E.items():
            ss = (s0, s1); add = 0; full = [None, None]
            for X in (0, 1):
                f, ad = s.cat(X, tok(w, X), ss[X]); add = add + ad
                if X != Xv:
                    f, ad = s.cat(X, f, tok(zend, X)); add = add + ad
                full[X] = f
            fa = full[Xa]; fo = full[1 - Xa]
            assert fo[0] == 'c' and fo[1] == ()           # the other class starts with the tower token of w
            keyA = ('o', fa[1]) if fa[0] == 'o' else ('c', fa[1], fa[2])
            if Xv is None: assert fa[0] == 'c' and fa[4] == () and fo[4] == (); nb = None
            elif Xv == Xa: nb = ('same',) if fa[0] == 'o' else ('T', fa[3], striptail(fa[4]))
            else: assert fa[0] == 'c' and fa[4] == (); nb = ('T', fo[3], striptail(fo[4]))
            v = c + add; old = red.get((keyA, nb))
            if old is None or lt(v, old[0]): red[(keyA, nb)] = (v, it)
        out = []
        for (keyA, nb), (v, it) in red.items():
            for idx, (kap, a, po) in enumerate(anchors):
                tot = C0 + kap + v; first = None
                if keyA[0] == 'c': first = s.eng.cost(a, po + keyA[1], s.tower(Xa, keyA[2])); tot = tot + first
                if nb is None: anc = None
                elif nb[0] == 'same': anc = (a, striptail(po + keyA[1]))
                else: anc = (s.tower(Xv, nb[1]), nb[2])
                out.append((tot, anc, (tag, idx, w, it, zend)))
        return out
    def run(s, prev):
        """prev = {'F','SI','SII': {cond: [(kappa, cfg, events)]}, 'beta'} of level m-1 (anchors already as engine
        configurations).  Returns terms {'F','SI','SII': {cond: [(kappa, cfg, events, provenance)]}} and the
        requirements for beta: (list over tau of (terms A, terms B), detour term)."""
        m = s.m; lo = s.lo; phi = cls(m); c = 1 - phi; k = m - 1; hi = max(m - 3, 0); eng = s.eng
        Fp, SIp, SIIp, bp = prev['F'], prev['SI'], prev['SII'], prev['beta']
        T = {'F': {}, 'SI': {}, 'SII': {}}
        rel = lambda cond, lvl: tuple((lvl - i, d) for i, d in cond)
        get = lambda P, cond: P[rel(cond, m - 1)]
        def add(nm, cond, kap, a, po, prov): T[nm].setdefault(rel(cond, m), []).append((kap, a, norm(po), prov))
        def mir(lst): return [(kap, eng.cfg(2 - a[0], tuple(2 - d for d in a[1]), a[2]), tuple((2 - p, dl) for p, dl in po)) for kap, a, po in lst]
        mirc = lambda cond: tuple((i, 2 - d) for i, d in cond)
        W2 = descs(k, phi, 2, lo); W0 = descs(k, phi, 0, lo)       # T_{m-1} = Gamma_m(0,1) and its mirror Gamma_m(1,2)
        for zp in descs(k, c, 2, lo):                              # z' in T'_{m-1}; targets z = z'.q of F_m and SI_m
            zc = zp[3]; c2 = ((m, 2),) + zc; c1 = ((m, 1),) + zc
            for i, (kap, a, po) in enumerate(get(SIIp, zc)):
                add('F', c2, 1 + bp + kap, a, po, ('F2Dir', i))                                   # F, q=2, Dir
                add('SI', c1, kap, a, po, ('SI1', i))                                             # SI, q=1
                add('SI', c2, s.two_mu + s.two_mu + kap, a, po, ('SI2Det', i))                           # SI, q=2, Det
            for w1 in W2:                                                                         # F, q=2, Det
                for w2 in W0:
                    E = s.chain([w1, w2, zp], k, [(m, 1, 2, w2)])
                    for v, anc, pv in s.finish(E, w1, zp, get(Fp, w1[3]), c, phi, 2, 'F2Det'): add('F', c2, v, anc[0], anc[1], pv)
            for w in W2:                                                                          # F, q=1, Dir
                for v, anc, pv in s.finish(s.chain([w, zp], k, []), w, zp, get(Fp, w[3]), c, phi, 1, 'F1Dir'): add('F', c1, v, anc[0], anc[1], pv)
            for w in W0:
                anch = mir(get(SIp, mirc(w[3]))); E = s.chain([w, zp], k, [])
                for v, anc, pv in s.finish(E, w, zp, anch, c, phi, 2 + bp, 'F1Det'): add('F', c1, v, anc[0], anc[1], pv)   # F, q=1, Det
                for v, anc, pv in s.finish(E, w, zp, anch, c, phi, 1, 'SI2Dir'): add('SI', c2, v, anc[0], anc[1], pv)      # SI, q=2, Dir
        for zp in descs(k, phi, 2, lo):                            # z' in T_{m-1}; targets z = z'.2 of SII_m
            zc = zp[3]
            cst = tuple((i, d) for i, d in zc if i > hi); ext = tuple(d for i, d in reversed(zc) if i <= hi)
            def addx(v, a, po, pv):                                # extension by the digit of disc m-3
                add('SII', cst, v, eng.cfg(a[0], a[1] + ext, a[2]), tuple((p, dl + len(ext)) for p, dl in po), pv)
            for w in W0:                                                                          # SII, Dir
                for v, anc, pv in s.finish(s.chain([w, zp], k, []), w, zp, mir(get(SIp, mirc(w[3]))), c, c, 1, 'SIIDir'): addx(v, anc[0], anc[1], pv)
            for i, (kap, a, po) in enumerate(get(SIp, zc)): addx(s.two_mu + s.two_mu + kap, a, po, ('SIIDet', i, zp))   # SII, Det
        req = []
        for w in W2:                                               # beta: Dir through w, bounds (A) and (B)
            A = [(k1 + k2 + eng.cost(a1, p1 + ((0, 0),) + p2[::-1], a2), (i1, i2)) for i1, (k1, a1, p1) in enumerate(get(Fp, w[3])) for i2, (k2, a2, p2) in enumerate(get(SIp, w[3]))]
            Bv = [(v, pv) for v, _, pv in s.finish(s.chain([w, SEP], k, []), w, SEP, get(Fp, w[3]), c, None, 0, 'betaB')]
            req.append((rel(w[3], m - 1), A, Bv))
        return T, req, bp + s.two_mu + s.two_mu
def dominator(term, table, eng):
    """index of an anchor (kappa*, a*, po*) of `table` with po* a subsequence of po and kappa* + d3(a*, a) <= kappa"""
    kap, a, po = term[:3]
    for i, (k2, a2, po2) in enumerate(table):
        if subseq(po2, po) and eng.total(a2) == eng.total(a):
            d = eng.cost(a2, (), a)
            if le(k2 + d, kap): return i, d
    return None
def check_level(m, prev, cur, eng, n, two_mu, collect=None):
    """all checks of one level.  cur = {'F','SI','SII', 'beta', 'obj'}.  Returns (number of terms, list of failures)."""
    st = Step(m, eng, n, two_mu); T, req, det = st.run(prev); bad = []; cnt = 0; phi = cls(m)
    for nm in ('F', 'SI', 'SII'):
        for cond, lst in T[nm].items():
            if cond not in cur[nm]: bad.append((nm, cond, 'condition missing')); continue
            seen = {}
            for t in lst:
                kk = (t[0], t[1], t[2])
                if kk in seen: seen[kk][1] += 1; continue
                dm = dominator(t, cur[nm][cond], eng); seen[kk] = [dm, 1, t[3]]; cnt += 1
                if dm is None: bad.append((nm, cond, t[:3]))
            if collect is not None: collect[(nm, cond)] = seen
    # beta_m <= 1 + A_tau for every tau (bound (beta A) of Section 4.5)  and  beta_m <= beta_{m-1} + 2*2^mu
    beta = cur['beta']; choice = {}
    for tau, A, Bv in req:
        okA = all(le(beta, 1 + v) for v, _ in A); okB = all(le(beta, 1 + v) for v, _ in Bv)
        choice[tau] = ('A' if okA else '') + ('B' if okB else '')
        if not okA: bad.append(('beta', tau))            # the text uses bound (A) only; (B) is computed for the record
    if not le(beta, det): bad.append(('beta', 'Det'))
    # obj_m <= kappa + cost(a, po, T_1) for every anchor of F_m[(1,1)]
    hi = max(m - 3, 0); cond = tuple((m - i, 1) for i in range(m, hi, -1) if cls(i) == phi)
    objv = [kap + eng.cost(a, po, st.tower(phi, 1)) for kap, a, po in cur['F'][cond]]
    if not all(le(cur['obj'], v) for v in objv): bad.append(('obj',))
    if collect is not None: collect['beta'] = (req, det, choice); collect['obj'] = objv
    return cnt, bad

# ------------------------------------------------------------------ tables from anchors.json
def fr(x): return Fr(x)
def load(path=None):
    return json.load(open(path or os.path.join(HERE, 'anchors.json')))
def cond_key(c): return tuple(tuple(x) for x in c)
def int_table(L, eng):
    """integer table of one level: configurations are digit strings, smallest disc first"""
    out = {'beta': L['beta'], 'obj': L.get('obj')}
    for nm in ('F', 'SI', 'SII'):
        out[nm] = {}
        for cond, kap, a, po in L[nm]:
            digs = tuple(int(ch) for ch in a)
            out[nm].setdefault(cond_key(cond), []).append((kap, eng.cfg(0, digs, 0), tuple(tuple(e) for e in po)))
    return out
def height_off(nm, lvl):
    """Lemma E4: the anchors of F, SI (resp. SII) at level lvl are configurations of floor(lvl/2) + off discs"""
    if nm in ('F', 'SI'): return -2 if lvl % 2 == 0 else -1
    return -1
def sym_table(R, lvl_parity, eng, shift):
    """closed-form table of a residue, as data for a level of parity lvl_parity; forms rewritten with k' = k - shift"""
    out = {'beta': shifted([fr(x) for x in R['beta']], shift), 'obj': shifted([fr(x) for x in R['obj']], shift)}
    for nm in ('F', 'SI', 'SII'):
        out[nm] = {}
        for cond, coef, top, base, po in R[nm]:
            th = height_off(nm, lvl_parity) - len(top) - shift      # height = k' + off = k - shift + off
            out[nm].setdefault(cond_key(cond), []).append((shifted([fr(x) for x in coef], shift), eng.cfg(base, tuple(top), th), tuple(tuple(e) for e in po)))
    return out
def cand(M):
    """the candidate values b_m, c_m, d_m of the paper (Proposition 1 there; proof.md Section 1)"""
    h = lambda k: 2 ** k - 1; b = [0, 1]; c = [0, 1]; d = [0, 1]
    for n in range(2, M + 1):
        if n % 2 == 0: b.append(c[n - 1] + h((n - 1) // 2) + 1); c.append(b[n - 1] + h((n - 1) // 2) + 1); d.append(b[n - 2] + 3 * h((n - 2) // 2) + 2)
        else: b.append(d[n - 1] + h((n - 1) // 2) + 1); c.append(b[n - 2] + 2 * h((n - 1) // 2) + h((n - 2) // 2) + 2); d.append(b[n - 1] + h((n - 1) // 2) + 1)
    return b, c, d
def sym_setup(r):
    """representative level of residue r, heights (as offsets from k) and 2^mu (Lemma E4)"""
    m = 30 + r if r else 36
    n = (-2, -2) if m % 2 == 0 else (-2, -1)             # (even discs, odd discs) <= m-4 : k-2, k-2  /  k-2, k-1
    two_mu = Form(Fr(1, 2)) if m % 2 == 0 else Form(1)   # 2^mu = 2^(n_phi + 1)
    return m, n, two_mu, (1 if m % 2 == 0 else 0)

# ====================================================================== PART 2 (new: U/proof.md) ============================
RMAX_U = 16                    # longest event sequence between two towers for which Lemma E2 is (re)proved here (part T)
XTAG = frozenset(['F2Dir'])    # provenance "the first window disc moves once, 0 -> 2, at sep": the path passes through X

class IntCtx:
    """exact integers at concrete levels.  One engine; configurations are absolute."""
    sym = False
    def __init__(s, J): s.J = J; s.e = Eng(False); s.cache = {}
    def eng(s, L): return s.e
    def hts(s, L): lo = max(L - 4, 0); return (nd(0, lo), nd(1, lo))
    def two_mu(s, L): return 2 ** nd(cls(L), L - 1)
    def table(s, L, U=None):
        if L in s.cache: return s.cache[L]
        J = s.J
        if L <= J['M0']: t = int_table(J['levels'][L], s.e)
        else:
            R = J['residues'][L % 6]; k = L // 2
            def val(coef):
                v = Form(*[fr(x) for x in coef]).at(k); assert v.denominator == 1, "closed form not integral"
                return int(v)
            t = {'beta': val(R['beta']), 'obj': val(R['obj'])}
            for nm in ('F', 'SI', 'SII'):
                t[nm] = {}
                for cond, coef, top, base, po in R[nm]:
                    th = k + height_off(nm, L) - len(top); assert th >= 0
                    t[nm].setdefault(cond_key(cond), []).append((val(coef), s.e.cfg(0, (base,) * th + tuple(top), 0), tuple(tuple(e) for e in po)))
        s.cache[L] = t
        return t
    def conv(s, kap, a, L): return kap, a
    def pos(s, x): return x > 0
    def zero(s, x): return x == 0
class SymCtx:
    """closed forms in k = floor(level/2), one engine per level; valid for every level of the residue class with k >= Form.K0"""
    sym = True
    def __init__(s, J): s.J = J; s.engs = {}
    def eng(s, L):
        if L not in s.engs: s.engs[L] = Eng(True)
        return s.engs[L]
    def hts(s, L): return (-2, -2) if L % 2 == 0 else (-2, -1)
    def two_mu(s, L): return Form(Fr(1, 2)) if L % 2 == 0 else Form(1)
    def sh(s, U): return 1 if U % 2 == 0 else 0            # floor((U-1)/2) = floor(U/2) - sh
    def table(s, L, U=None):
        U = L if U is None else U; assert U in (L, L + 1)
        return sym_table(s.J['residues'][L % 6], L, s.eng(U), s.sh(U) if U == L + 1 else 0)
    def conv(s, kap, a, L):
        """a term of level L-1 (form in floor((L-1)/2), heights relative to it) rewritten for level L"""
        kap = Form.of(kap); sh = s.sh(L)
        return shifted((kap.a, kap.b, kap.c), sh), s.eng(L).cfg(a[0], a[1], a[2] - sh)
    def pos(s, x):
        try: return Form.of(x).sign() > 0
        except Incomparable: return False
    def zero(s, x): return Form.of(x).key() == (0, 0, 0)

def full_F_terms(ctx, L):
    """all terms of F_L (branches B1-B4) built from the TABLE of level L-1, with their branch tag; deduplicated"""
    st = Step(L, ctx.eng(L), ctx.hts(L), ctx.two_mu(L)); T, req, det = st.run(ctx.table(L - 1, L)); out = {}
    for cond, lst in T['F'].items():
        seen = {}
        for kap, a, po, prov in lst:
            key = (Form.of(kap).key() if ctx.sym else kap, a, po)
            seen.setdefault(key, [kap, a, po, set()])[3].add(prov[0])
        out[cond] = [(kap, a, po, frozenset(t)) for kap, a, po, t in seen.values()]
    return out
def lift(ctx, terms, L):
    """terms of level L-1 as anchors for the step of level L"""
    out = {}
    for cond, lst in terms.items():
        out[cond] = []
        for kap, a, po, tags in lst:
            kap2, a2 = ctx.conv(kap, a, L); out[cond].append((kap2, a2, po, tags))
    return out
def F1_terms(ctx, L, prevF, only_ones):
    """terms of F_L[(1,t)] (disc L ends on its parity peg):
       F1Dir (B3): disc L moves once, 0 -> 1, at w; first leg bounded by the anchors prevF[cond w] (each with a tag set);
       F1Det (B4): disc L moves 0 -> 2 at sep, 2 -> 1 at w; bounded by beta_{L-1} and the mirrored SI table of level L-1.
       Returns {cond: [(kappa, cfg, events, prov)]}, prov = ('F1Dir', tags of the anchor) or ('F1Det',)."""
    eng = ctx.eng(L); st = Step(L, eng, ctx.hts(L), ctx.two_mu(L)); m = L; lo = st.lo; phi = cls(m); c = 1 - phi; k = m - 1
    tab = ctx.table(L - 1, L); SIp = tab['SI']; bp = tab['beta']
    rel = lambda cond, lvl: tuple((lvl - i, d) for i, d in cond)
    mir = lambda lst: [(kap, eng.cfg(2 - a[0], tuple(2 - d for d in a[1]), a[2]), tuple((2 - p, dl) for p, dl in po)) for kap, a, po in lst]
    mirc = lambda cond: tuple((i, 2 - d) for i, d in cond)
    W2 = descs(k, phi, 2, lo); W0 = descs(k, phi, 0, lo); out = {}
    for zp in descs(k, c, 2, lo):
        zc = zp[3]
        if only_ones and any(d != 1 for i, d in zc): continue
        c1 = rel(((m, 1),) + zc, m); lst = out.setdefault(c1, [])
        for w in W2:
            anchors = prevF[rel(w[3], m - 1)]
            for tot, anc, pv in st.finish(st.chain([w, zp], k, []), w, zp, [x[:3] for x in anchors], c, phi, 1, 'F1Dir'):
                lst.append((tot, anc[0], norm(anc[1]), ('F1Dir', anchors[pv[1]][3])))
        for w in W0:
            for tot, anc, pv in st.finish(st.chain([w, zp], k, []), w, zp, mir(SIp[rel(mirc(w[3]), m - 1)]), c, phi, 2 + bp, 'F1Det'):
                lst.append((tot, anc[0], norm(anc[1]), ('F1Det',)))
    return out, st
def is_X(prov): return prov[0] == 'F1Dir' and prov[1] == XTAG

def check_cd(ctx, n, exempt=True):
    """objective (c) (n odd) / (d) (n even) at level n = d(0^n, t_n).  Every branch other than
       [disc n once at w, disc n-1 once 0 -> 2 at sep_{n-2}] must give a bound > obj_n.  Returns (ok, statistics)."""
    prevF = lift(ctx, full_F_terms(ctx, n - 1), n)
    terms, st = F1_terms(ctx, n, prevF, True); eng = ctx.eng(n); obj = ctx.table(n, n)['obj']; T1 = st.tower(cls(n), 1)
    assert len(terms) == 1
    ok = True; nstrict = 0; ntight = 0; bad = []
    for cond, lst in terms.items():
        for kap, a, po, prov in lst:
            d = kap + eng.cost(a, po, T1) - obj
            if ctx.pos(d): nstrict += 1
            elif exempt and is_X(prov) and ctx.zero(d): ntight += 1
            else: ok = False; bad.append((str(d), prov))
    return ok and ntight >= 1, dict(strict=nstrict, tight_X=ntight, bad=bad[:3], nprev=sum(len(l) for l in prevF.values()))
def check_b(ctx, n, exempt=True):
    """objective (b) at level n: B_n = 1 + min_z [d(0^{n-1}, z) + d(z, sep_{n-1})] (Dir) or Det.  Every branch other than
       [z_{n-1} = 1, disc n-1 once at w, disc n-2 once 0 -> 2 at sep_{n-3}] must give a bound > beta_n."""
    m = n - 1
    prevF = lift(ctx, full_F_terms(ctx, m - 1), m)                 # terms of level n-2, as anchors at level n-1
    terms, st = F1_terms(ctx, m, prevF, False)                     # composite terms of F_{n-1}[(1,t)]
    eng = ctx.eng(n); tabm = ctx.table(m, n); beta = ctx.table(n, n)['beta']
    ok = True; nstrict = 0; ntight = 0; bad = []; ncomp = 0
    for cond, lst in terms.items():
        assert cond[0] == (0, 1)
        seen = {}
        for kap, a, po, prov in lst:
            kap2, a2 = ctx.conv(kap, a, n); key = (Form.of(kap2).key() if ctx.sym else kap2, a2, po)
            seen.setdefault(key, [kap2, a2, po, []])[3].append(prov)
        ncomp += len(seen)
        for kap, a, po, provs in seen.values():
            for k2, a2, p2 in tabm['SI'][cond]:
                d = 1 + kap + k2 + eng.cost(a, po + ((0, 0),) + p2[::-1], a2) - beta
                if ctx.pos(d): nstrict += 1
                elif exempt and all(is_X(p) for p in provs) and ctx.zero(d): ntight += 1
                else: ok = False; bad.append((str(d), cond, provs[:2]))
    ntab = 0
    for cond, lst in tabm['F'].items():                            # z_{n-1} = 2: the table of level n-1 suffices
        if cond[0] != (0, 2): continue
        for k1, a1, p1 in lst:
            for k2, a2, p2 in tabm['SI'][cond]:
                d = 1 + k1 + k2 + eng.cost(a1, p1 + ((0, 0),) + p2[::-1], a2) - beta; ntab += 1
                if not ctx.pos(d): ok = False; bad.append((str(d), cond, 'table'))
    det = tabm['beta'] + ctx.two_mu(n) + ctx.two_mu(n) - beta       # Det_b(n) >= beta_{n-1} + 2*2^mu  (Theorem G.3)
    if not ctx.pos(det): ok = False; bad.append((str(det), 'Det'))
    return ok and ntight >= 1, dict(strict=nstrict, tight_X=ntight, table_pairs=ntab, composites=ncomp, bad=bad[:3])

def check_tables(J, rep):
    """re-verification of the tables (Theorem J): parts T, H, I, J, S, R of ../extract/check_extraction.py, same logic."""
    M0 = J['M0']; K0 = J['K0']; N0 = J['N0']; res = J['residues']; levels = J['levels']
    ie = Eng(False); se = Eng(True); Form.K0 = N0 + 1; good = True; cntT = 0
    keys = [(a, (), b) for a in range(3) for b in range(3) if a != b]
    for a in (0, 2):
        for r in range(1, Eng.RMAX + 1):
            pegs = tuple(a if i % 2 == 0 else 2 - a for i in range(r)); keys.append((a, pegs, pegs[-1]))
    for a, pegs, b in keys:
        ev = tuple((p, 0) for p in pegs); want = Form(1, 0, len(pegs) - 1)
        basev = ie.cost(ie.cfg(a, (), N0), ev, ie.cfg(b, (), N0))
        stepv = se.cost(se.cfg(a, (), 0), ev, se.cfg(b, (), 0), force=True)
        good = good and basev == want.at(N0) and stepv == want; cntT += 1
    rep('T', good, f"Lemma E2: {cntT} tower costs 2^n + r - 1 (r <= {Eng.RMAX} events): base n = {N0}, induction step n >= {N0+1}")
    good = True
    for m in range(8, 60):
        k = m // 2; lo = m - 4; phi = cls(m); c = 1 - phi; n = (-2, -2) if m % 2 == 0 else (-2, -1)
        good = good and nd(0, lo) == k + n[0] and nd(1, lo) == k + n[1] and nd(phi, m - 1) == nd(phi, lo) + 1
        good = good and nd(phi, m - 3) == k + height_off('F', m) and nd(c, m - 3) == k + height_off('SII', m)
        good = good and nd(c, lo) == (m - 1) // 2 + height_off('F', m - 1) and nd(phi, lo) == (m - 1) // 2 + height_off('SII', m - 1)
    rep('H', good, "heights of the anchor configurations and 2^mu (Lemma E4), levels 8..59 by counting")
    b, c, d = cand(140); good = True; tot = 0; t0 = time.time()
    prev = {'F': {(): [(0, ie.cfg(0, (), 0), ())]}, 'SI': {(): [(0, ie.cfg(0, (), 0), ())]}, 'SII': {(): [(0, ie.cfg(0, (), 0), ())]}, 'beta': 0}
    good = good and levels[0]['beta'] == 0
    for m in range(1, M0 + 1):
        cur = int_table(levels[m], ie); lo = max(m - 4, 0)
        cnt, bad = check_level(m, prev, cur, ie, (nd(0, lo), nd(1, lo)), 2 ** nd(cls(m), m - 1), {}); tot += cnt
        good = good and not bad and cur['beta'] == b[m] and cur['obj'] == (c[m] if m % 2 else d[m]); prev = cur
    rep('I', good, f"integer tables, levels 1..{M0}: {tot} terms, each dominated by an anchor of its level; beta_m = b_m, obj_m = c_m/d_m [{time.time()-t0:.0f}s]")
    Form.K0 = K0; good = True; symM0 = sym_table(res[M0 % 6], M0, se, 0)
    for nm in ('F', 'SI', 'SII'):
        A = {(cd, kap, a, po) for cd, l in prev[nm].items() for kap, a, po in l}; Bs = set()
        for cd, l in symM0[nm].items():
            for kap, a, po in l:
                base, top, th = a; Bs.add((cd, kap.at(M0 // 2), ie.cfg(0, (base,) * (M0 // 2 + th) + top, 0), po))
        good = good and A == Bs
    good = good and symM0['beta'].at(M0 // 2) == prev['beta'] and symM0['obj'].at(M0 // 2) == prev['obj'] and M0 // 2 >= K0
    rep('J', good, f"the integer table of level {M0} is the closed-form table of residue {M0 % 6} at k = {M0//2}")
    good = True; ncase = 0; t0 = time.time()
    for r in range(6):
        m, n, two_mu, sh = sym_setup(r); se = Eng(True)
        prevS = sym_table(res[(r - 1) % 6], m - 1, se, sh); curS = sym_table(res[r], m, se, 0); coll = {}
        cnt, bad = check_level(m, prevS, curS, se, n, two_mu, coll); ncase += cnt
        good = good and not bad and any(Form.of(v) == curS['obj'] for v in coll['obj'])
    rep('S', good, f"closed-form tables, 6 residues: {ncase} terms, each dominated for all k >= {K0}; beta, obj inequalities [{time.time()-t0:.0f}s]")
    good = True; F6 = lambda r, key: [fr(x) for x in res[r % 6][key]]
    for r in range(6):
        sh = 1 if r % 2 == 0 else 0
        be = Form(*F6(r, 'beta')); ob = Form(*F6(r, 'obj')); ob1 = shifted(F6(r - 1, 'obj'), sh); be2 = shifted(F6(r - 2, 'beta'), 1)
        good = good and be == ob1 + Form(Fr(1, 2 ** sh)) and ob == be2 + (Form(Fr(5, 2), 0, -1) if r % 2 else Form(Fr(3, 2), 0, -1))
    for m in range(M0, 141):
        good = good and Form(*F6(m, 'beta')).at(m // 2) == b[m] and Form(*F6(m, 'obj')).at(m // 2) == (c[m] if m % 2 else d[m])
    rep('R', good, f"closed forms of beta, obj satisfy the recursions of b, c, d and equal b_m, c_m/d_m for m = {M0}..140")
def check_L(rep):
    """the two tight pairs of proof.md Section 2:  L(X_b, sep_n) = b_n - b_{n-3},  L(X_cd, t_n) = c_n/d_n - b_{n-2}"""
    b, c, d = cand(200); h = lambda k: 2 ** k - 1; good = True
    for n in range(6, 201):
        kc = nd(cls(n), n - 3); kf = nd(1 - cls(n), n - 3)          # numbers of discs <= n-3 of the class of n / of n-1
        good = good and b[n] - b[n - 3] == (1 + h(kc) + 1 + h(kc + 1)) + (h(kf) + 1 + h(kf))
        a = nd(cls(n), n - 2); bb = nd(1 - cls(n), n - 2)           # discs <= n-2 of the class of n / of n-1
        good = good and (c[n] if n % 2 else d[n]) - b[n - 2] == (h(a) + 1 + h(a)) + (1 + h(bb))
    rep('L', good, "class-projection length of X_b -> sep_n equals b_n - b_{n-3}, of X_cd -> t_n equals c_n/d_n - b_{n-2}, n = 6..200")

def main(J=None, argv=(), quiet=False, exempt=True):
    t00 = time.time(); ok = True
    if J is None: J = json.load(open(os.path.join(HERE, 'tables.json')))
    Eng.N0 = J['N0']; Eng.RMAX = RMAX_U
    def rep(name, good, msg):
        nonlocal ok; ok = ok and good
        if not quiet or not good: print(f"{name}: {msg}: {'OK' if good else 'FAILED'}", flush=True)
    try:
        if '--skip-tables' not in argv: check_tables(J, rep)
        check_L(rep)
        Form.K0 = J['K0']; NI = range(7, 61) if '--quick' not in argv else range(31, 33)
        for nm, fn in (('UB', check_b), ('UCD', check_cd)):
            t0 = time.time(); good = True; stats = []; rmax = 0; minth = 0
            for r in range(6):
                ctx = SymCtx(J); n = 36 + r; g, st = fn(ctx, n, exempt); good = good and g; stats.append((r, st))
                rmax = max([rmax] + [e.rmax for e in ctx.engs.values()]); minth = min([minth] + [e.minth for e in ctx.engs.values()])
            lo = 33 if nm == 'UB' else 32
            rep(nm + '-sym', good, f"objective {'(b)' if nm=='UB' else '(c)/(d)'}, all n >= {lo}, 6 residues, forms certified for k >= {Form.K0}: every branch not through X gives a bound > optimum [{time.time()-t0:.0f}s]")
            for r, st in stats:
                if not quiet or not good: print(f"      n = {r} mod 6: {st}")
            if not quiet: print(f"      (longest event sequence between towers: {rmax} <= {Eng.RMAX}; smallest tower: k{minth} discs)")
            t0 = time.time(); good = True; ctx = IntCtx(J); stats = []
            for n in NI:
                g, st = fn(ctx, n, exempt); good = good and g; stats.append((n, st))
            rep(nm + '-int', good, f"objective {'(b)' if nm=='UB' else '(c)/(d)'}, n = {NI[0]}..{NI[-1]} in integers: the same [{time.time()-t0:.0f}s]")
            for n, st in stats:
                if not quiet or not good: print(f"      n = {n}: {st}")
    except (AssertionError, Incomparable, KeyError, IndexError, ValueError, ZeroDivisionError) as e:
        ok = False
        print(f"EXCEPTION ({type(e).__name__}: {e}): FAILED", flush=True)
    if not quiet: print(f"CHECK U: {'ALL OK' if ok else 'FAILED'}   [{time.time()-t00:.0f}s]")
    return ok
if __name__ == "__main__":
    sys.exit(0 if main(argv=sys.argv[1:]) else 1)
