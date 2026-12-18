"""audit-opus: independent implementation of the gate3 lower-bound step (derivation.md Sections 2-4),
written from derivation.md only, before reading gen.py.

Positions: 0 = N1, 1 = own parity peg, 2 = N2.  Disc i has class i % 2.
State of the anchor system at level m:
  F[cond], SI[cond], SII[cond]: lists of anchors (kappa, a, po)
  a  : tuple of digits (smallest disc first) of the free-class discs <= m-3
  po : tuple of events (peg, delta)
  beta, obj: integers.
"""
import sys
from functools import lru_cache
from walk3 import cost, normalize

sys.setrecursionlimit(100000)


def ncls(cls, L):
    """number of discs i in 1..L of class cls (= i % 2)"""
    if L <= 0:
        return 0
    return sum(1 for i in range(1, L + 1) if i % 2 == cls)


def tower(j, n):
    return (j,) * n


def subseq(s, t):
    it = iter(t)
    return all(x in it for x in s)


def sig_cfg(a):
    return tuple(2 - x if x != 1 else 1 for x in a)


def sig_ev(po):
    return tuple(((2 - p) if p != 1 else 1, d) for (p, d) in po)


def condI(m):
    """free discs of type-I gate set at level m (class of m), > m-3, descending"""
    return [i for i in (m, m - 2) if i >= 1]


def condII(m):
    return [i for i in (m - 1,) if i >= 1]


def all_digit_tuples(n, vals):
    if n == 0:
        return [()]
    return [(v,) + t for v in vals for t in all_digit_tuples(n - 1, vals)]


# ---------- nodes and itineraries (Section 3) ----------
# node: ('sep',) or ('G', cls, j, ((disc, digit), ...)) ; digit lookup for discs above lo

def node_digit(N, i):
    if N[0] == 'sep':
        return 1
    _, cls, j, fd = N
    if i % 2 == cls:
        return j
    return dict(fd)[i]


def token(N, X):
    if N[0] == 'sep':
        return ('T', 1)
    _, cls, j, fd = N
    if X == cls:
        return ('T', j)
    return ('E', 2 - j)


class Ctx:
    def __init__(self, k, lo):
        self.k = k
        self.lo = lo
        self.n = {0: ncls(0, lo), 1: ncls(1, lo)}
        self.memo = {}

    def tw(self, X, j):
        return BK.tower(X, j)

    # summaries: ('o', evs) or ('c', pre, f, l, post)
    def strip(self, s):
        if s[0] == 'o':
            return ('o', normalize(s[1]))
        _, pre, f, l, post = s
        pre = list(normalize(pre))
        post = list(normalize(post))
        while pre and pre[-1][0] != f:   # T_f satisfies (p,0) iff p != f
            pre.pop()
        while post and post[0][0] != l:
            post.pop(0)
        return ('c', tuple(pre), f, l, tuple(post))

    def single(self, tok):
        if tok[0] == 'T':
            return ('c', (), tok[1], tok[1], ())
        return ('o', ((tok[1], 0),))

    def cat(self, X, s1, s2):
        if s1[0] == 'o' and s2[0] == 'o':
            return self.strip(('o', s1[1] + s2[1])), 0
        if s1[0] == 'o':
            return self.strip(('c', s1[1] + s2[1], s2[2], s2[3], s2[4])), 0
        if s2[0] == 'o':
            return self.strip(('c', s1[1], s1[2], s1[3], s1[4] + s2[1])), 0
        add = BK.cost(self.tw(X, s1[3]), s1[4] + s2[1], self.tw(X, s2[2]))
        return self.strip(('c', s1[1], s1[2], s2[3], s2[4])), add

    def catd(self, D1, D2, plus):
        out = {}
        for (a0, a1), c1 in D1.items():
            for (b0, b1), c2 in D2.items():
                s0, e0 = self.cat(0, a0, b0)
                s1, e1 = self.cat(1, a1, b1)
                key = (s0, s1)
                v = c1 + c2 + e0 + e1 + plus
                if key not in out or v < out[key]:
                    out[key] = v
        return out

    def gate_nodes(self, kp, a, b):
        """nodes of Gamma_{kp}(a,b) (states of kp-1 discs), free digits on discs lo < i <= kp-1"""
        if {a, b} == {0, 2}:
            return [('sep',)]
        ap = a if a != 1 else b
        j = 2 - ap
        cl = kp % 2
        frees = [i for i in range(self.lo + 1, kp) if i % 2 != cl]
        res = []
        for digs in all_digit_tuples(len(frees), (j, 1)):
            res.append(('G', cl, j, tuple(zip(frees, digs))))
        return res

    def E(self, X, Y, kp):
        key = (X, Y, kp)
        if key in self.memo:
            return self.memo[key]
        if kp == self.lo:
            r = {}
            s0, e0 = self.cat(0, self.single(token(X, 0)), self.single(token(Y, 0)))
            s1, e1 = self.cat(1, self.single(token(X, 1)), self.single(token(Y, 1)))
            r[(s0, s1)] = e0 + e1
        else:
            p, q = node_digit(X, kp), node_digit(Y, kp)
            if p == q:
                r = self.E(X, Y, kp - 1)
            else:
                rr = 3 - p - q
                r = {}

                def merge(D):
                    for kk, v in D.items():
                        if kk not in r or v < r[kk]:
                            r[kk] = v
                for U in self.gate_nodes(kp, p, q):
                    merge(self.catd(self.E(X, U, kp - 1), self.E(U, Y, kp - 1), 1))
                for U1 in self.gate_nodes(kp, p, rr):
                    for U2 in self.gate_nodes(kp, rr, q):
                        D = self.catd(self.E(X, U1, kp - 1), self.E(U1, U2, kp - 1), 0)
                        merge(self.catd(D, self.E(U2, Y, kp - 1), 2))
        self.memo[key] = r
        return r


# ---------- completion rule ----------

def drop_tail0(po):
    po = list(po)
    while po and po[-1][0] == 0:
        po.pop()
    return tuple(po)


def complete(ctx, C0, anchors, c, phi, D, Xv):
    """anchors: first-leg anchors (kappa, a, po) for class c (configs on c-discs <= lo).
    Returns list of new anchors (kappa', a', po') (Xv a class) or list of ints (Xv None)."""
    out = []
    for key, C in D.items():
        sc, sp = key[c], key[phi]
        for (kap, a, po) in anchors:
            extra = 0
            new = None
            if sc[0] == 'o':
                assert Xv == c, (sc, Xv)
                new = (a, po + sc[1])
            else:
                _, pre, f, l, post = sc
                extra = BK.cost(a, po + pre, ctx.tw(c, f))
                if Xv == c:
                    new = (ctx.tw(c, l), post)
                else:
                    assert post == (), sc
            assert sp[0] == 'c'
            if Xv == phi:
                new = (ctx.tw(phi, sp[3]), sp[4])
            elif sp[4] != ():
                assert False, sp
            kk = C0 + kap + C + extra
            if Xv is None:
                out.append(kk)
            else:
                out.append((kk, new[0], drop_tail0(new[1])))
    return out


def prune(lst):
    lst = list(dict.fromkeys(lst))

    def dom(x, y):  # x dominates y
        return subseq(x[2], y[2]) and x[0] + BK.cost(x[1], (), y[1]) <= y[0]
    keep = []
    for i, x in enumerate(lst):
        drop = False
        for j, y in enumerate(lst):
            if j != i and dom(y, x) and (not dom(x, y) or j < i):
                drop = True
                break
        if not drop:
            keep.append(x)
    return keep


def psi(anchors, zlow):
    return min(k + cost(a, po, zlow) for (k, a, po) in anchors)


# ---------- the step ----------

def initial():
    return dict(m=0, F={(): [(0, (), ())]}, SI={(): [(0, (), ())]}, SII={(): [(0, (), ())]}, beta=0, obj=0)


class NumBackend:
    def __init__(self, m):
        lo = max(m - 4, 0)
        self.n = {0: ncls(0, lo), 1: ncls(1, lo)}
        self.pw = 2 ** ((m - 1) // 2)
        self.m = m

    def tower(self, X, j):
        return tower(j, self.n[X])

    def cost(self, x, ev, y):
        return cost(x, ev, y)

    def mir(self, a):
        return sig_cfg(a)

    def ext(self, a, t):
        return a + (t,)

    def size(self, a):
        return len(a)

    def zero(self):
        return 0


BK = None


def step(P, backend=None):
    global BK
    m = P['m'] + 1
    BK = backend(m) if backend is not None else NumBackend(m)
    phi = m % 2
    c = 1 - phi
    k = m - 1
    lo = max(m - 4, 0)
    mu = (m - 1) // 2
    pw = BK.pw
    ctx = Ctx(k, lo)
    bprev = P['beta']
    Fp, SIp, SIIp = P['F'], P['SI'], P['SII']

    # conds at level m-1
    cI = condI(m - 1)     # free c-discs of T_{m-1} (descending)
    cII = condII(m - 1)   # free phi-disc of T'_{m-1}
    # sanity: these are exactly the free discs above lo
    assert cI == [i for i in range(k, lo, -1) if i % 2 == c], (m, cI)
    assert cII == [i for i in range(k, lo, -1) if i % 2 == phi], (m, cII)

    def nodeT(tau):        # element of T_{m-1} = G_{m-1}(phi, 2), c-digits tau on cI
        return ('G', phi, 2, tuple(zip(cI, tau)))

    def nodeSigT(tau):     # element of sigma T_{m-1} = G_{m-1}(phi, 0), c-digits tau in {0,1}
        return ('G', phi, 0, tuple(zip(cI, tau)))

    def nodeTp(tau):       # element of T'_{m-1} = G_{m-1}(c, 2), phi-digits tau on cII
        return ('G', c, 2, tuple(zip(cII, tau)))

    def sig_t(tau):
        return tuple(2 - x if x != 1 else 1 for x in tau)

    def mirror(anchs):
        return [(kk, BK.mir(a), sig_ev(po)) for (kk, a, po) in anchs]

    TI = all_digit_tuples(len(cI), (2, 1))
    TS = all_digit_tuples(len(cI), (0, 1))
    TII = all_digit_tuples(len(cII), (2, 1))
    sep = ('sep',)

    F, SI, SII = {}, {}, {}

    def add(dct, key, anchs):
        dct.setdefault(key, []).extend(anchs)

    # ---- F_m and SI_m : z = z'.q, z' in T'_{m-1}, cond(z) = (q,) + tau'
    for t2 in TII:
        zp = nodeTp(t2)
        for q in (1, 2):
            key = (q,) + t2
            if q == 2:
                # F1: Dir at sep
                add(F, key, [(1 + bprev + kk, a, po) for (kk, a, po) in SIIp[t2]])
                # F2: Det 0->1 at w1 in T, 1->2 at w2 in sigma T
                for t1 in TI:
                    for ts in TS:
                        D = ctx.catd(ctx.E(nodeT(t1), nodeSigT(ts), k), ctx.E(nodeSigT(ts), zp, k), 0)
                        add(F, key, complete(ctx, 2, Fp[t1], c, phi, D, phi))
                # SI q=2 Dir: 1->2 at w in sigma T
                for ts in TS:
                    D = ctx.E(nodeSigT(ts), zp, k)
                    add(SI, key, complete(ctx, 1, mirror(SIp[sig_t(ts)]), c, phi, D, phi))
                # SI q=2 Det
                add(SI, key, [(2 * pw + kk, a, po) for (kk, a, po) in SIIp[t2]])
            else:
                # F3: Dir 0->1 at w in T
                for t1 in TI:
                    D = ctx.E(nodeT(t1), zp, k)
                    add(F, key, complete(ctx, 1, Fp[t1], c, phi, D, phi))
                # F4: Det 0->2 at sep, 2->1 at w in sigma T
                for ts in TS:
                    D = ctx.E(nodeSigT(ts), zp, k)
                    add(F, key, complete(ctx, 2 + bprev, mirror(SIp[sig_t(ts)]), c, phi, D, phi))
                # SI q=1
                add(SI, key, list(SIIp[t2]))

    # ---- SII_m: z = z'.2, z' in T_{m-1} with c-digits t1 (= (z_{m-1}, z_{m-3}))
    raw = {}
    for t1 in TI:
        zp = nodeT(t1)
        lst = []
        for ts in TS:
            D = ctx.E(nodeSigT(ts), zp, k)
            lst += complete(ctx, 1, mirror(SIp[sig_t(ts)]), c, phi, D, c)
        lst += [(2 * pw + kk, a, po) for (kk, a, po) in SIp[t1]]
        raw[t1] = lst
    for t1, lst in raw.items():
        if m - 3 >= 1:
            assert len(t1) == 2 and cI[1] == m - 3
            key = (t1[0],)
            ext = [(kk, BK.ext(a, t1[1]), tuple((p, d + 1) for (p, d) in po)) for (kk, a, po) in lst]
            add(SII, key, ext)
        else:
            assert len(t1) <= 1
            add(SII, t1, lst)

    # ---- beta_m
    Det = bprev + 2 * pw
    best = None
    for t1 in TI:
        A = min(k1 + k2 + BK.cost(a1, po1 + ((0, 0),) + tuple(reversed(po2)), a2)
                for (k1, a1, po1) in Fp[t1] for (k2, a2, po2) in SIp[t1])
        D = ctx.E(nodeT(t1), sep, k)
        B = min(complete(ctx, 0, Fp[t1], c, phi, D, None))
        v = max(A, B)
        best = v if best is None or v < best else best
    beta = min(1 + best, Det)

    for dct in (F, SI, SII):
        for kk in dct:
            dct[kk] = prune(dct[kk])

    # sanity on anchor sizes
    nF = ncls(phi, m - 3)
    nII = ncls(c, m - 3)
    for dct, nn in ((F, nF), (SI, nF), (SII, nII)):
        for kk, lst in dct.items():
            for (_, a, _) in lst:
                assert BK.size(a) == nn, (m, BK.size(a), nn)

    allone = tuple(1 for _ in condI(m))
    obj = min(kk + BK.cost(a, po, BK.tower(phi, 1)) for (kk, a, po) in F[allone])
    return dict(m=m, F=F, SI=SI, SII=SII, beta=beta, obj=obj)


def cand(N):
    a = [0] * (N + 1); b = [0] * (N + 1); c = [0] * (N + 1); d = [0] * (N + 1)
    h = lambda k: 2 ** k - 1
    for n in range(1, N + 1):
        if n == 1:
            a[1] = b[1] = c[1] = d[1] = 1
            continue
        a[n] = 2 * b[n - 1] + 1
        if n % 2 == 0:
            b[n] = c[n - 1] + h((n - 1) // 2) + 1
            c[n] = b[n - 1] + h((n - 1) // 2) + 1
            d[n] = b[n - 2] + 3 * h((n - 2) // 2) + 2
        else:
            b[n] = d[n - 1] + h((n - 1) // 2) + 1
            c[n] = b[n - 2] + 2 * h((n - 1) // 2) + h((n - 2) // 2) + 2
            d[n] = b[n - 1] + h((n - 1) // 2) + 1
    return a, b, c, d


if __name__ == '__main__':
    import time
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    a, b, c, d = cand(M)
    P = initial()
    for m in range(1, M + 1):
        t = time.time()
        P = step(P)
        target = c[m] if m % 2 == 1 else d[m]
        na = [len(P['F'][kk]) for kk in sorted(P['F'])]
        print('m=%d beta=%d b=%d obj=%d cand=%d defb=%d defo=%d nF=%s nSI=%s nSII=%s [%.1fs]' % (
            m, P['beta'], b[m], P['obj'], target, b[m] - P['beta'], target - P['obj'],
            na, [len(P['SI'][kk]) for kk in sorted(P['SI'])], [len(P['SII'][kk]) for kk in sorted(P['SII'])],
            time.time() - t), flush=True)
