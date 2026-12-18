"""audit-opus: independent all-m certificate for MY implementation of the step (mystep.py).

  T  three-peg tower costs cost_n(T_a, full-scope events, T_b) = A 2^n + C, proved by induction on n.
  S  for each residue r mod 6, MY step run on symbolic values (alpha 2^k + beta k + gamma, every comparison certified for
     all k >= K0) maps MY fitted closed forms of residue r-1 exactly onto those of residue r; anchor heights are checked.
  B  my integer run equals my closed forms at the base levels.
  R  the closed forms of beta, obj satisfy the recursions of b, c, d.
Nothing here imports gen.py / cert.py / h3walk.py.
"""
import sys
import pickle
from fractions import Fraction as Fr
import walk3
import mystep
from mystep import initial, step, ncls, cand, normalize, subseq

sys.setrecursionlimit(100000)


class Incomparable(Exception):
    pass


class Form:
    K0 = None
    __slots__ = ('a', 'b', 'c')

    def __init__(s, a=0, b=0, c=0):
        s.a, s.b, s.c = Fr(a), Fr(b), Fr(c)

    @staticmethod
    def lift(x):
        return x if isinstance(x, Form) else Form(0, 0, x)

    def __add__(s, o):
        o = Form.lift(o)
        return Form(s.a + o.a, s.b + o.b, s.c + o.c)
    __radd__ = __add__

    def __sub__(s, o):
        o = Form.lift(o)
        return Form(s.a - o.a, s.b - o.b, s.c - o.c)

    def __rsub__(s, o):
        return Form.lift(o) - s

    def __mul__(s, t):
        assert not isinstance(t, Form)
        return Form(s.a * t, s.b * t, s.c * t)
    __rmul__ = __mul__

    def at(s, k):
        return s.a * 2 ** k + s.b * k + s.c

    def key(s):
        return (s.a, s.b, s.c)

    def __eq__(s, o):
        return s.key() == Form.lift(o).key()

    def __hash__(s):
        return hash(s.key())

    def sign(s):
        """sign valid for every integer k >= K0, or raise.  f > 0 on [K0, oo) if a >= 0, f(K0) > 0 and
        f(K0+1) - f(K0) = a 2^K0 + b >= 0 (then the increments a 2^k + b are >= 0 for all k >= K0)."""
        if s.key() == (0, 0, 0):
            return 0
        K = Form.K0
        for sg in (1, -1):
            a, b, c = sg * s.a, sg * s.b, sg * s.c
            if a >= 0 and a * 2 ** K + b >= 0 and a * 2 ** K + b * K + c > 0:
                return sg
        raise Incomparable(repr(s))

    def __lt__(s, o): return (Form.lift(o) - s).sign() > 0
    def __le__(s, o): return (Form.lift(o) - s).sign() >= 0
    def __gt__(s, o): return (s - Form.lift(o)).sign() > 0
    def __ge__(s, o): return (s - Form.lift(o)).sign() >= 0
    def __repr__(s): return '(%s)2^k+(%s)k+(%s)' % (s.a, s.b, s.c)


# ---- symbolic configurations: tower of (k - e) smallest discs on `base`, then explicit digits `top` (smallest first)
def cfg(top, base, e):
    top = tuple(top)
    while top and top[0] == base:
        top = top[1:]
        e -= 1
    return ('Z', top, base, e)


def hoff(x):
    return len(x[1]) - x[3]       # total height = k + hoff


def peel(x):
    _, top, base, e = x
    if top:
        return top[-1], cfg(top[:-1], base, e)
    return base, cfg((), base, e + 1)


def ssat(x, ev):
    p, d = ev
    _, top, base, e = x
    t = len(top)
    # the tower must keep at least one in-scope disc for every k >= K0
    assert Form.K0 - e - max(d - t, 0) >= 1, (x, ev)
    if base == p:
        return False
    return p not in top[:max(t - d, 0)]


TT = {}
WORKLIST = []
N0 = 6


def tform(a, pegs, b):
    key = (a, pegs, b)
    if key not in TT:
        v9 = walk3.cost((a,) * 9, tuple((p, 0) for p in pegs), (b,) * 9)
        v10 = walk3.cost((a,) * 10, tuple((p, 0) for p in pegs), (b,) * 10)
        A = Fr(v10 - v9, 2 ** 9)
        TT[key] = (A, v9 - A * 2 ** 9)
        WORKLIST.append(key)
    return TT[key]


SMEMO = {}


def scost(x, ev, y, force=False):
    assert hoff(x) == hoff(y), (x, y)
    ev = list(normalize(ev))
    while ev and ssat(x, ev[0]):
        ev.pop(0)
    while ev and ssat(y, ev[-1]):
        ev.pop()
    ev = tuple(ev)
    key = (x, ev, y)
    if not force:
        if not ev and x == y:
            return Form(0)
        if not x[1] and not y[1] and x[3] == y[3] and all(d == 0 for _, d in ev):
            assert Form.K0 - x[3] >= N0
            A, C = tform(x[2], tuple(p for p, _ in ev), y[2])
            return Form(A / 2 ** x[3], 0, C)
        if key in SMEMO:
            return SMEMO[key]
    p, xs = peel(x)
    q, ys = peel(y)
    r = len(ev)
    evm = tuple((pp, max(d - 1, 0)) for (pp, d) in ev)
    blocks = [d == 0 for (_, d) in ev]
    eo = -(hoff(x) - 1)
    tw = {j: cfg((), j, eo) for j in range(3)}
    lab = {(p, 0, 'S'): Form(0)}
    changed = True
    while changed:
        changed = False
        for (d, i, s), cv in list(lab.items()):
            src = xs if s == 'S' else tw[s]
            for d2 in range(3):
                if d2 == d:
                    continue
                l = 3 - d - d2
                for i2 in range(i, r + 1):
                    if i2 > i and blocks[i2 - 1] and ev[i2 - 1][0] == d:
                        break
                    w = cv + 1 + scost(src, evm[i:i2], tw[l])
                    st = (d2, i2, l)
                    if st not in lab or w < lab[st]:
                        lab[st] = w
                        changed = True
    best = None
    for (d, i, s), cv in lab.items():
        if d == q and all(not (blocks[t] and ev[t][0] == d) for t in range(i, r)):
            v = cv + scost(xs if s == 'S' else tw[s], evm[i:], ys)
            if best is None or v < best:
                best = v
    assert best is not None
    if not force:
        SMEMO[key] = best
    return best


class SymBackend:
    """level m of a given parity, k = floor(m/2); class-X discs <= lo = m-4 number k - e[X]."""
    def __init__(self, m):
        self.m = m
        self.k = m // 2
        self.e = {0: 2, 1: 2} if m % 2 == 0 else {0: 2, 1: 1}
        # check e against the integer count at this representative (the offset depends only on parity)
        for X in (0, 1):
            assert ncls(X, m - 4) == self.k - self.e[X]
        self.pw = Form(Fr(1, 2)) if m % 2 == 0 else Form(1)
        assert 2 ** ((m - 1) // 2) == self.pw.at(self.k)

    def tower(self, X, j):
        return cfg((), j, self.e[X])

    def cost(self, x, ev, y):
        return scost(x, ev, y)

    def mir(self, a):
        return cfg(tuple(2 - d if d != 1 else 1 for d in a[1]), 2 - a[2] if a[2] != 1 else 1, a[3])

    def ext(self, a, t):
        return cfg(a[1] + (t,), a[2], a[3])

    def size(self, a):
        return self.k + hoff(a)       # total height at the representative k; offset is k-independent


def shape(a):
    if len(a) == 0:
        return ((), None)
    t = 0
    while t < len(a) and a[t] == a[0]:
        t += 1
    return (tuple(a[t:]), a[0])


def table_int(P):
    out = {('beta',): P['beta'], ('obj',): P['obj']}
    for nm in ('F', 'SI', 'SII'):
        for cond, lst in P[nm].items():
            for (kk, a, po) in lst:
                key = (nm, cond, shape(a), po)
                assert key not in out
                out[key] = kk
    return out


def table_sym(P):
    out = {('beta',): P['beta'], ('obj',): P['obj']}
    for nm in ('F', 'SI', 'SII'):
        for cond, lst in P[nm].items():
            for (kk, a, po) in lst:
                key = (nm, cond, (a[1], a[2]), po)
                assert key not in out
                out[key] = Form.lift(kk)
    return out


def fit3(pts):
    M = [[Fr(2 ** k), Fr(k), Fr(1), Fr(v)] for k, v in pts]
    for i in range(3):
        piv = next(r for r in range(i, 3) if M[r][i] != 0)
        M[i], M[piv] = M[piv], M[i]
        M[i] = [x / M[i][i] for x in M[i]]
        for r in range(3):
            if r != i:
                M[r] = [x - M[r][i] * y for x, y in zip(M[r], M[i])]
    return Form(M[0][3], M[1][3], M[2][3])


def family(CFr, m, shift):
    """symbolic profiles of level m-1 (closed forms CFr written in k' = k - shift), for the step at level m"""
    lvl = m - 1
    e = {0: 2, 1: 2} if m % 2 == 0 else {0: 2, 1: 1}
    P = dict(m=lvl, F={}, SI={}, SII={}, beta=None, obj=None)
    for key, f in CFr.items():
        g = Form(f.a / 2 ** shift, f.b, f.c - f.b * shift)
        if key[0] == 'beta':
            P['beta'] = g
            continue
        if key[0] == 'obj':
            continue
        nm, cond, (top, base), po = key
        X = (lvl % 2) if nm in ('F', 'SI') else 1 - (lvl % 2)
        a = cfg(top, base, e[X] + len(top))
        # height of an anchor of level m-1 = #class-X discs <= (m-1)-3 = lo
        assert ncls(X, m - 4) == m // 2 + hoff(a)
        P[nm].setdefault(cond, []).append((g, a, po))
    return P


if __name__ == '__main__':
    MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 140
    FIT0 = 20
    K0 = 15
    ok = True
    # ---- integer run (my implementation) and fit
    P = initial()
    levels = [P]
    for m in range(1, MMAX + 1):
        P = step(P)
        levels.append(P)
    tabs = {m: table_int(levels[m]) for m in range(FIT0, MMAX + 1)}
    CF = {}
    for r in range(6):
        ms = [m for m in range(FIT0, MMAX + 1) if m % 6 == r]
        keys = set(tabs[ms[0]])
        for m in ms:
            if set(tabs[m]) != keys:
                ok = False
                print('anchor key set not periodic', r, m)
        CF[r] = {}
        for key in keys:
            pts = [(m // 2, tabs[m][key]) for m in ms]
            f = fit3(pts[:3])
            if not all(f.at(kk) == v for kk, v in pts):
                ok = False
                print('NO FIT', r, key)
            CF[r][key] = f
    print('fit: my anchor tables periodic mod 6 on %d..%d and fitted exactly: %s; constants per residue %s'
          % (FIT0, MMAX, ok, [len(CF[r]) for r in range(6)]), flush=True)
    pickle.dump(CF, open('my_closed_forms.pkl', 'wb'))

    # ---- S: symbolic step
    Form.K0 = K0
    for reps in ((36, 41), (90, 95), (1002, 1007)):
        for m in range(reps[0], reps[1] + 1):
            r = m % 6
            assert m // 2 >= K0
            shift = 1 if m % 2 == 0 else 0
            prev = family(CF[(r - 1) % 6], m, shift)
            out = step(prev, SymBackend)
            got = table_sym(out)
            want = CF[r]
            good = set(got) == set(want) and all(got[kk] == want[kk] for kk in want)
            ok = ok and good
            print('S: m=%d (residue %d): symbolic step of my closed forms -> my closed forms: %s (%d constants)'
                  % (m, r, good, len(got)), flush=True)
            if not good:
                for kk in sorted(set(got) | set(want), key=repr):
                    if got.get(kk) != want.get(kk):
                        print('   DIFF', kk, got.get(kk), want.get(kk))
    # ---- X: symbolic costs vs numeric
    bad = 0
    cnt = 0
    for (x, ev, y), f in list(SMEMO.items()):
        for kk in (K0, K0 + 1, K0 + 7):
            xn = (x[2],) * (kk - x[3]) + x[1]
            yn = (y[2],) * (kk - y[3]) + y[1]
            cnt += 1
            if walk3.cost(xn, ev, yn) != f.at(kk):
                bad += 1
    ok = ok and bad == 0
    print('X: %d numeric checks of symbolic costs: %d mismatches' % (cnt, bad), flush=True)
    # ---- T: tower table by induction
    Form.K0 = N0 + 1
    SMEMO.clear()
    done = 0
    while WORKLIST:
        key = WORKLIST.pop()
        a, pegs, b = key
        A, C = TT[key]
        base_ok = all(walk3.cost((a,) * n, tuple((p, 0) for p in pegs), (b,) * n) == A * 2 ** n + C
                      for n in range(N0, N0 + 6))
        stepv = scost(cfg((), a, 0), tuple((p, 0) for p in pegs), cfg((), b, 0), force=True)
        good = base_ok and stepv == Form(A, 0, C)
        ok = ok and good
        done += 1
        if not good:
            print('TOWER FAIL', key, A, C, stepv)
    print('T: %d tower forms proved (base n=%d, step n>=%d): %s' % (done, N0, N0 + 1, ok), flush=True)
    for key in sorted(TT):
        print('     cost(T%d, pegs %s, T%d) = %s 2^n + %s' % (key[0], list(key[1]), key[2], TT[key][0], TT[key][1]))
    # ---- B: base levels
    for m in range(28, 37):
        want = {kk: f.at(m // 2) for kk, f in CF[m % 6].items()}
        good = table_int(levels[m]) == want
        print('B: level %d integer run == closed forms: %s' % (m, good))
        if m >= 30:
            ok = ok and good
    # ---- R: candidates
    Form.K0 = K0
    good = True
    for r in range(6):
        be, ob = CF[r][('beta',)], CF[r][('obj',)]
        sh = 1 if r % 2 == 0 else 0
        o1 = CF[(r - 1) % 6][('obj',)]
        ob1 = Form(o1.a / 2 ** sh, o1.b, o1.c - o1.b * sh)
        b2 = CF[(r - 2) % 6][('beta',)]
        be2 = Form(b2.a / 2, b2.b, b2.c - b2.b)
        good = good and be == ob1 + Form(Fr(1, 2 ** sh))
        good = good and ob == be2 + (Form(Fr(5, 2), 0, -1) if r % 2 else Form(Fr(3, 2), 0, -1))
    a_, b_, c_, d_ = cand(40)
    for m in range(28, 41):
        good = good and CF[m % 6][('beta',)].at(m // 2) == b_[m]
        good = good and CF[m % 6][('obj',)].at(m // 2) == (c_[m] if m % 2 else d_[m])
    ok = ok and good
    print('R: beta/obj forms satisfy the candidate recursions and match at m=28..40: %s' % good)
    for r in range(6):
        print('   r=%d beta=%s obj=%s' % (r, CF[r][('beta',)], CF[r][('obj',)]))
    print('MY CERTIFICATE', 'OK' if ok else 'FAILED')
