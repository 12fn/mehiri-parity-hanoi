# gate3/gen.py -- polynomial-size "anchor system with three levels of look-ahead" for the parity-constrained
# four-peg Tower of Hanoi.  See derivation.md.  For each level m it produces rigorous lower bounds
#   F_m   : d(0^m , z)  for z in G_m(cls(m+1),2)      ("type I" gate set, free class = class of m)
#   SI_m  : d(sep_m, z) for z in G_m(cls(m+1),2)
#   SII_m : d(sep_m, z) for z in G_m(cls(m),2)        ("type II", free class = class of m-1)
#   beta_m <= B_m = d(0^m, sep_m),   obj_m <= C_m (m odd), D_m (m even)
# each profile being  min over anchors (kappa, a, po) in A[cond(z)] of  kappa + cost(a, po, z_low),  where cond(z) = digits
# of the free discs > m-3 of z, z_low = free-class digits of the discs <= m-3, and cost is the constrained three-peg
# walk of h3walk.py (po = events "peg p empty among all discs except the delta largest", in order; po = () gives d3).
# The step is written over a backend B (numbers + three-peg configurations) so that the same code runs on integers
# (this file) and on closed forms alpha*2^k + beta*k + gamma (cert.py).
# usage: python3 gen.py M            (table up to M)
#        python3 gen.py M validate   (compare every profile with the exact metric on the whole gate sets; M <= 16 or so)
#        python3 gen.py M dump FILE  (pickle of all profiles)
import sys, itertools, time, os
import h3walk
HERE = os.path.dirname(os.path.abspath(__file__))
def cls(i): return i % 2
def nd(X, l): return (l + 1) // 2 if X == 1 else l // 2      # number of discs of class X among 1..l
SEP = ('s',)
O = ('o', ())
def norm(ev):
    out = []
    for e in ev:
        if not out or out[-1] != e: out.append(e)
    return tuple(out)
def descs(k, c, j, lo):
    """elements of G_k(c,j) with the free digits of the discs lo < i <= k made explicit"""
    free = [i for i in range(k, lo, -1) if cls(i) != c]
    return [('g', c, j, tuple(zip(free, ch))) for ch in itertools.product((j, 1), repeat=len(free))]
def digit(N, i):
    if N[0] == 's': return 1
    if cls(i) == N[1]: return N[2]
    for d, v in N[3]:
        if d == i: return v
    raise KeyError
def mirc(cond): return tuple((i, 2 - d) for i, d in cond)
def mirev(ev): return tuple((2 - p, h) for p, h in ev)
def shift(ev, t): return tuple((p, h + t) for p, h in ev)
def striptail(ev):
    ev = list(norm(ev))
    while ev and ev[-1][0] == 0: ev.pop()        # targets have free digits in {1,2}: 'peg 0 empty' holds at the end
    return tuple(ev)
def rel(cond, m): return tuple((m - i, d) for i, d in cond)   # conditions are stored relative to the level
class NumB:
    """integer backend at level m"""
    def __init__(s, m):
        lo = max(m - 4, 0); s.n = (nd(0, lo), nd(1, lo)); s.two_mu = 2 ** nd(cls(m), m - 1)
    def tower(s, X, j): return (j,) * s.n[X]
    def extend(s, a, ext): return a + tuple(ext)
    def mir(s, a): return tuple(2 - d for d in a)
    def cost(s, x, ev, y):
        assert all(0 <= dl <= len(x) for _, dl in ev)
        return h3walk.cost(x, tuple((p, len(x) - dl) for p, dl in ev), y)
class Ctx:
    """second legs: `depth` levels of Prop 3.2 from level k down to level lo, then class projection.
    A chain of class-X tokens is summarised as ('o', events) (no tower token) or ('c', pre, a, b, post):
    events `pre`, tower on a, ..., tower on b, events `post`; the cost between the first and last tower is already counted."""
    def __init__(s, lo, B):
        s.lo = lo; s.B = B; s.memo = {}
    def tok(s, N, X):
        if N[0] == 's': return ('c', (), 1, 1, ())
        if N[1] == X: return ('c', (), N[2], N[2], ())
        return ('o', ((2 - N[2], 0),))
    def cat(s, X, s1, s2):
        if s1[0] == 'o':
            if s2[0] == 'o': return ('o', norm(s1[1] + s2[1])), 0
            return ('c', norm(s1[1] + s2[1]), s2[2], s2[3], s2[4]), 0
        if s2[0] == 'o': return ('c', s1[1], s1[2], s1[3], norm(s1[4] + s2[1])), 0
        return ('c', s1[1], s1[2], s2[3], s2[4]), s.B.cost(s.B.tower(X, s1[3]), s1[4] + s2[1], s.B.tower(X, s2[2]))
    def expand(s, X, Y, k):
        key = (X, Y, k)
        if key in s.memo: return s.memo[key]
        if k == s.lo: res = {(O, O): 0}
        else:
            p = digit(X, k); q = digit(Y, k)
            if p == q: res = s.expand(X, Y, k - 1)
            else:
                res = {}; r = 3 - p - q
                def wps(a, b):
                    if {a, b} == {0, 2}: return [SEP]
                    a1 = a if b == 1 else b
                    return descs(k - 1, cls(k), 2 - a1, s.lo)
                def put(kk, v):
                    old = res.get(kk)
                    if old is None or v < old: res[kk] = v
                for U in wps(p, q):
                    for kk, v in s.chain([X, U, Y], k - 1).items(): put(kk, v + 1)
                for U1 in wps(p, r):
                    for U2 in wps(r, q):
                        for kk, v in s.chain([X, U1, U2, Y], k - 1).items(): put(kk, v + 2)
        s.memo[key] = res
        return res
    def chain(s, nodes, k):
        cur = s.expand(nodes[0], nodes[1], k)
        for idx in range(1, len(nodes) - 1):
            U = nodes[idx]; nxt = s.expand(U, nodes[idx + 1], k); t0 = s.tok(U, 0); t1 = s.tok(U, 1); new = {}
            for (a0, a1), c1 in cur.items():
                b0, ad0 = s.cat(0, a0, t0); b1, ad1 = s.cat(1, a1, t1)
                for (e0, e1), c2 in nxt.items():
                    f0, x0 = s.cat(0, b0, e0); f1, x1 = s.cat(1, b1, e1)
                    v = c1 + c2 + ad0 + ad1 + x0 + x1; kk = (f0, f1); old = new.get(kk)
                    if old is None or v < old: new[kk] = v
            cur = new
        return cur
    def finish(s, E, w, zend, anchors, Xa, Xv):
        """first leg: d(source, w) >= kappa + cost(a, po, w_low) (class Xa = free class of w); second leg(s): E.
        returns list of (total, new anchor or None); new anchors are (configuration of the class-Xv discs <= lo, events)."""
        B = s.B; red = {}
        for (s0, s1), c in E.items():
            ss = (s0, s1); add = 0; full = [None, None]
            for X in (0, 1):
                f, ad = s.cat(X, s.tok(w, X), ss[X]); add = add + ad
                if X != Xv:
                    f, ad = s.cat(X, f, s.tok(zend, X)); add = add + ad
                full[X] = f
            fa = full[Xa]
            keyA = ('o', fa[1]) if fa[0] == 'o' else ('c', fa[1], fa[2])
            if Xv is None: nb = None
            elif Xv == Xa: nb = ('same',) if fa[0] == 'o' else ('T', fa[3], striptail(fa[4]))
            else: nb = ('T', full[Xv][3], striptail(full[Xv][4]))
            kk = (keyA, nb); v = c + add; old = red.get(kk)
            if old is None or v < old: red[kk] = v
        out = []
        for (keyA, nb), v in red.items():
            for kap, a, po in anchors:
                tot = kap + v
                if keyA[0] == 'c': tot = tot + B.cost(a, po + keyA[1], B.tower(Xa, keyA[2]))
                if nb is None: anc = None
                elif nb[0] == 'same': anc = (a, striptail(po + keyA[1]))
                else: anc = (B.tower(Xv, nb[1]), nb[2])
                out.append((tot, anc))
        return out
def subseq(u, v):
    it = iter(v)
    return all(e in it for e in u)
def prune(lst, B):
    """(k,a,po) is dropped if some kept (k2,a2,po2) has po2 a subsequence of po and k2 + d3(a2,a) <= k:
    then k2 + cost(a2,po2,z) <= k2 + d3(a2,a) + cost(a,po2,z) <= k + cost(a,po,z) for every z."""
    lst = sorted(set(lst), key=lambda t: (t[0], len(t[2]), t[1], t[2])); keep = []
    for k, a, po in lst:
        if not any(subseq(po2, po) and k2 + B.cost(a2, (), a) <= k for k2, a2, po2 in keep): keep.append((k, a, po))
    return keep
def step(m, prev, B, do_prune=True):
    """prev = (F, SI, SII, beta) at level m-1 (conditions relative to m-1); returns (F, SI, SII, beta, obj) at level m."""
    Fp, SIp, SIIp, bp = prev[:4]
    lo = max(m - 4, 0); S = Ctx(lo, B); phi = cls(m); c = 1 - phi; k = m - 1; hi = max(m - 3, 0)
    F = {}; SI = {}; SII = {}
    get = lambda P, cond: P[rel(cond, m - 1)]
    def add(P, cond, kap, a): P.setdefault(rel(cond, m), []).append((kap, a[0], a[1]))
    def mira(lst): return [(kap, B.mir(a), mirev(po)) for kap, a, po in lst]
    W2 = descs(k, phi, 2, lo); W0 = descs(k, phi, 0, lo)
    for zp in descs(k, c, 2, lo):                       # z' in G_{m-1}(c,2), free class phi
        zc = zp[3]; c2 = ((m, 2),) + zc; c1 = ((m, 1),) + zc
        # ---- F, q = 2
        for kap, a, po in get(SIIp, zc): add(F, c2, 1 + bp + kap, (a, po))        # Dir: 0 -> 2 at sep
        for w1 in W2:                                                            # Det: 0 -> 1 -> 2
            for w2 in W0:
                for v, anc in S.finish(S.chain([w1, w2, zp], k), w1, zp, get(Fp, w1[3]), c, phi): add(F, c2, 2 + v, anc)
        # ---- F, q = 1
        for w in W2:                                                             # Dir: 0 -> 1
            for v, anc in S.finish(S.chain([w, zp], k), w, zp, get(Fp, w[3]), c, phi): add(F, c1, 1 + v, anc)
        for w in W0:                                                             # Det: 0 -> 2 (sep) -> 1
            anch = mira(get(SIp, mirc(w[3])))
            for v, anc in S.finish(S.chain([w, zp], k), w, zp, anch, c, phi): add(F, c1, 2 + bp + v, anc)
        # ---- SI, q = 1: disc m does not move
        for kap, a, po in get(SIIp, zc): add(SI, c1, kap, (a, po))
        # ---- SI, q = 2
        for w in W0:                                                             # Dir: 1 -> 2
            anch = mira(get(SIp, mirc(w[3])))
            for v, anc in S.finish(S.chain([w, zp], k), w, zp, anch, c, phi): add(SI, c2, 1 + v, anc)
        for kap, a, po in get(SIIp, zc): add(SI, c2, 2 * B.two_mu + kap, (a, po))  # Det: 1 -> 0 -> 2 (second move at sep)
    for zp in descs(k, phi, 2, lo):                     # z' in G_{m-1}(phi,2), free class c ; z = z'.2 in G_m(phi,2)
        zc = zp[3]
        cst = tuple((i, d) for i, d in zc if i > hi); ext = tuple(d for i, d in reversed(zc) if i <= hi)
        for w in W0:                                                             # Dir: 1 -> 2
            anch = mira(get(SIp, mirc(w[3])))
            for v, anc in S.finish(S.chain([w, zp], k), w, zp, anch, c, c):
                add(SII, cst, 1 + v, (B.extend(anc[0], ext), shift(anc[1], len(ext))))
        for kap, a, po in get(SIp, zc):                                          # Det: 1 -> 0 -> 2 (second move at sep)
            add(SII, cst, 2 * B.two_mu + kap, (B.extend(a, ext), shift(po, len(ext))))
    # ---- beta
    best = None
    for w in W2:
        A = min(k1 + k2 + B.cost(a1, p1 + ((0, 0),) + p2[::-1], a2) for k1, a1, p1 in get(Fp, w[3]) for k2, a2, p2 in get(SIp, w[3]))
        Bv = min(v for v, _ in S.finish(S.chain([w, SEP], k), w, SEP, get(Fp, w[3]), c, None))
        t = A + Bv - min(A, Bv) + 1
        if best is None or t < best: best = t
    beta = min(1 + best, bp + 2 * B.two_mu)
    if do_prune:
        for P in (F, SI, SII):
            for cd in P: P[cd] = prune(P[cd], B)
    # ---- objective (c) for m odd, (d) for m even: the element of the type-I gate with the free class on 1
    cond = tuple((m - i, 1) for i in range(m, hi, -1) if cls(i) == phi)
    obj = min(kap + B.cost(a, po, B.tower(phi, 1)) for kap, a, po in F[cond])
    return F, SI, SII, beta, obj
def base(): return ({(): [(0, (), ())]}, {(): [(0, (), ())]}, {(): [(0, (), ())]}, 0, 0)
def evalprof(P, m, freecls, z):
    """z: full state (tuple, z[i-1] = digit of disc i)."""
    hi = max(m - 3, 0)
    cond = tuple((m - i, z[i - 1]) for i in range(m, hi, -1) if cls(i) == freecls)
    low = tuple(z[i - 1] for i in range(1, hi + 1) if cls(i) == freecls)
    return min(k + h3walk.cost(a, tuple((p, len(a) - dl) for p, dl in po), low) for k, a, po in P[cond])
def run(M):
    cur = base(); out = [cur]
    for m in range(1, M + 1):
        cur = step(m, cur, NumB(m)); out.append(cur)
    return out
if __name__ == "__main__":
    sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../scripts')))
    from candidates import abcd
    M = int(sys.argv[1]); val = len(sys.argv) > 2 and sys.argv[2] == 'validate'
    if val:
        sys.path.insert(0, os.path.join(HERE, '..', 'explore'))
        import bnd
        lv = bnd.build(M); D = bnd.exact_metric(lv, M)
    cur = base(); sh = lambda a: ''.join(map(str, a[::-1])); allp = [cur]; ok = True
    for m in range(1, M + 1):
        t0 = time.time(); cur = step(m, cur, NumB(m)); F, SI, SII, beta, ob = cur; allp.append(cur)
        a_, b_, c_, d_ = abcd(m); tgt = c_ if m % 2 else d_; ok = ok and beta == b_ and ob == tgt
        line = f"m={m:2d} beta={beta} b={b_} deficit_b={b_-beta} | {'C' if m%2 else 'D'}_m>={ob} cand={tgt} deficit={tgt-ob} | anchors F:{[len(v) for v in F.values()]} SI:{[len(v) for v in SI.values()]} SII:{[len(v) for v in SII.values()]} [{time.time()-t0:.1f}s]"
        if val:
            l = lv[m]; s0 = l.idx[bnd.pure(m, 0, 0)]; sp = l.sep; res = []
            assert beta <= D[m][s0, sp]
            for P, src, gc, fc, nm in ((F, s0, 1 - cls(m), cls(m), 'F'), (SI, sp, 1 - cls(m), cls(m), 'SI'), (SII, sp, cls(m), 1 - cls(m), 'SII')):
                worst = 10 ** 9; tight = 0; G = l.gidx[(gc, 2)]
                for zi in G:
                    z = l.states[zi]; lb = evalprof(P, m, fc, z); tr = int(D[m][src, zi])
                    assert lb <= tr, (nm, m, z, lb, tr)
                    worst = min(worst, tr - lb); tight += (lb == tr)
                res.append(f"{nm}: sound on {len(G)} states, tight at {tight}, min slack {worst}")
            line += " || " + "; ".join(res) + f"; B_m={int(D[m][s0,sp])}"
        print(line, flush=True)
        if 'show' in sys.argv and m >= M - 1:
            for nm, P in (('F', F), ('SI', SI), ('SII', SII)):
                for cd, v in sorted(P.items()): print("    ", nm, cd, [(sh(a), po, kk) for kk, a, po in v])
    print("ALL LEVELS: beta_m = b_m and objective bound = candidate:", ok)
    if 'dump' in sys.argv:
        import pickle; pickle.dump(allp, open(sys.argv[sys.argv.index('dump') + 1], 'wb'))
