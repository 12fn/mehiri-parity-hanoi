# gate3/cert.py -- exact certificate (Fractions only) that the anchor system of gen.py has the closed forms of
# closed_forms.py for ALL m >= M0, and that these give beta_m = b_m, obj_m = c_m (m odd) / d_m (m even).
# Parts:
#  T. tower table: cost_n(T_a, events, T_b) = A*2^n + C for all n >= N0   (induction on n, base by exact computation)
#  S. symbolic step: for each residue r mod 6 and all m = r (mod 6), m > M0: gen.step applied to the closed-form family
#     of level m-1 returns exactly the closed-form family of level m  (all comparisons decided for every k >= K0)
#  B. base: gen.py (integers) at level M0 equals the closed forms
#  R. the closed forms of beta and obj satisfy the recursion of the candidate sequences b, c, d; base cases
import sys, os, functools
from fractions import Fraction as Fr
import h3walk, gen, closed_forms
from fit import table
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../scripts')))
from candidates import abcd
N0 = 6          # tower table valid for towers of >= N0 discs
M0 = 30         # base level
class Incomparable(Exception): pass
class Form:
    """alpha*2^k + beta*k + gamma, as a function of the integer k >= Form.K0.  Comparisons are decided for ALL k >= K0
    or raise Incomparable."""
    K0 = None
    __slots__ = ('a', 'b', 'c')
    def __init__(s, a, b=0, c=0): s.a = Fr(a); s.b = Fr(b); s.c = Fr(c)
    @staticmethod
    def of(x): return x if isinstance(x, Form) else Form(0, 0, x)
    def __add__(s, o): o = Form.of(o); return Form(s.a + o.a, s.b + o.b, s.c + o.c)
    __radd__ = __add__
    def __sub__(s, o): o = Form.of(o); return Form(s.a - o.a, s.b - o.b, s.c - o.c)
    def __mul__(s, t): return Form(s.a * t, s.b * t, s.c * t)
    __rmul__ = __mul__
    def at(s, k): return s.a * 2 ** k + s.b * k + s.c
    def key(s): return (s.a, s.b, s.c)
    def __eq__(s, o): return s.key() == Form.of(o).key()
    def __hash__(s): return hash(s.key())
    def sign(s):
        """+1 if > 0 for all k >= K0, 0 if identically 0, -1 if < 0 for all k >= K0; else raise.
        Criterion for >0: value at K0 > 0 and the increment a*2^k + b >= a*2^K0 + b >= 0 for k >= K0 (needs a >= 0)."""
        if s.key() == (0, 0, 0): return 0
        for sg in (1, -1):
            a, b, c = sg * s.a, sg * s.b, sg * s.c
            if a >= 0 and a * 2 ** Form.K0 + b >= 0 and a * 2 ** Form.K0 + b * Form.K0 + c > 0: return sg
        raise Incomparable(repr(s))
    def __lt__(s, o): return (Form.of(o) - s).sign() > 0
    def __le__(s, o): return (Form.of(o) - s).sign() >= 0
    def __gt__(s, o): return (s - Form.of(o)).sign() > 0
    def __ge__(s, o): return (s - Form.of(o)).sign() >= 0
    def __repr__(s): return f"({s.a})*2^k+({s.b})*k+({s.c})"
# ---------------- symbolic three-peg configurations: explicit top digits over a tower of k - e discs ----------------
def mk(top, base, e):
    top = tuple(top)
    while top and top[0] == base: top = top[1:]; e -= 1      # absorb into the tower
    return ('C', top, base, e)
def peel(x):
    _, top, base, e = x
    return (top[-1], mk(top[:-1], base, e)) if top else (base, mk((), base, e + 1))
def height_off(x): return len(x[1]) - x[3]                   # total height = k + height_off
def sat(x, ev):
    """event (p, dl) holds in configuration x (the tower part is assumed non-empty)"""
    p, dl = ev; _, top, base, e = x
    assert dl - len(top) <= 3 and e + 3 <= Form.K0 - 1     # the tower (k - e discs, k >= K0) is taller than the part out of scope
    return p != base and p not in top[:max(len(top) - dl, 0)]
TT = {}; WORKLIST = []
def tower_form(a, pegs, b):
    """closed form (A, C) of cost_n(T_a, full-scope events pegs, T_b), FITTED at n = 9, 10 (proved in part T)"""
    key = (a, pegs, b)
    if key not in TT:
        v = [h3walk.cost((a,) * n, tuple((p, n) for p in pegs), (b,) * n) for n in (9, 10)]
        A = Fr(v[1] - v[0], 2 ** 9); TT[key] = (A, v[0] - A * 2 ** 9); WORKLIST.append(key)
    return TT[key]
MEMO = {}
def scost(x, ev, y, force_peel=False):
    assert height_off(x) == height_off(y)
    ev = list(gen.norm(ev))
    while ev and sat(x, ev[0]): ev.pop(0)
    while ev and sat(y, ev[-1]): ev.pop()
    ev = tuple(ev); key = (x, ev, y)
    if not force_peel:
        if not ev and x == y: return Form(0)
        if not x[1] and not y[1] and all(dl == 0 for _, dl in ev):
            assert x[3] <= Form.K0 - N0, "tower too small for the table"
            A, C = tower_form(x[2], tuple(p for p, _ in ev), y[2])
            return Form(A / 2 ** x[3], 0, C)
        if key in MEMO: return MEMO[key]
    p, xs = peel(x); q, ys = peel(y); r = len(ev)
    evs = tuple((pp, max(dl - 1, 0)) for pp, dl in ev); blk = [dl == 0 for _, dl in ev]
    eoff = -(height_off(x) - 1); tw = [mk((), l, eoff) for l in range(3)]
    dist = {(p, 0, -1): Form(0)}; changed = True
    while changed:                                       # label-correcting shortest paths; every comparison is uniform in k
        changed = False
        for (d, i, s), c in list(dist.items()):
            src = xs if s < 0 else tw[s]
            for i2 in range(i, r + 1):
                if i2 > i and ev[i2 - 1][0] == d and blk[i2 - 1]: break
                for d2 in range(3):
                    if d2 == d: continue
                    l = 3 - d - d2; c2 = c + scost(src, evs[i:i2], tw[l]) + 1; old = dist.get((d2, i2, l))
                    if old is None or c2 < old: dist[(d2, i2, l)] = c2; changed = True
    best = None
    for (d, i, s), c in dist.items():
        if d == q and all(not (ev[t][0] == d and blk[t]) for t in range(i, r)):
            v = c + scost(xs if s < 0 else tw[s], evs[i:], ys)
            if best is None or v < best: best = v
    assert best is not None
    if not force_peel: MEMO[key] = best
    return best
class SymB:
    """closed-form backend at a level m of the given parity, k = floor(m/2) >= K0"""
    def __init__(s, m):
        s.e = (2, 2) if m % 2 == 0 else (2, 1)           # class-X discs <= m-4 : k - e[X]
        s.two_mu = Form(Fr(1, 2)) if m % 2 == 0 else Form(1)
    def tower(s, X, j): return mk((), j, s.e[X])
    def extend(s, a, ext): return mk(a[1] + tuple(ext), a[2], a[3])
    def mir(s, a): return mk(tuple(2 - d for d in a[1]), 2 - a[2], a[3])
    def cost(s, x, ev, y): return scost(x, ev, y)
def cf_form(coef, shift_k):
    """closed form given in k' = k - shift_k, rewritten in k"""
    al, be, ga = coef
    return Form(al / 2 ** shift_k, be, ga - be * shift_k)
def family(r, m, shift_k):
    """profiles of a level = r (mod 6) from closed_forms.CF, as SymB data for the step at level m = level + 1"""
    lvl = m - 1; e = (2, 2) if m % 2 == 0 else (2, 1); F = {}; SI = {}; SII = {}; beta = None
    for key, coef in closed_forms.CF[r % 6].items():
        f = cf_form(coef, shift_k)
        if key[0] == 'beta': beta = f; continue
        if key[0] == 'obj': continue
        nm, cond, (top, base), po = key
        X = gen.cls(lvl) if nm in ('F', 'SI') else 1 - gen.cls(lvl)
        {'F': F, 'SI': SI, 'SII': SII}[nm].setdefault(cond, []).append((f, mk(top, base, e[X] + len(top)), po))
    return F, SI, SII, beta
def symtable(level):
    F, SI, SII, beta, obj = level; out = {('beta',): beta, ('obj',): obj}
    for nm, P in (('F', F), ('SI', SI), ('SII', SII)):
        for cond, lst in P.items():
            for kap, a, po in lst:
                key = (nm, cond, (a[1], a[2]), po); assert key not in out; out[key] = kap
    return out
if __name__ == "__main__":
    ok = True
    # ---------------- S: symbolic steps ----------------
    Form.K0 = (M0 + 1) // 2
    for r in range(6):
        m = M0 + 6 + r                                   # representative level (only parity and relative disc indices matter)
        shift_k = 1 if m % 2 == 0 else 0                 # floor((m-1)/2) = k - shift_k
        prev = family(r - 1, m, shift_k)
        got = symtable(gen.step(m, prev, SymB(m)))
        want = {key: Form(*coef) for key, coef in closed_forms.CF[r].items()}
        good = set(got) == set(want) and all(got[key] == want[key] for key in want)
        ok = ok and good
        print(f"S: residue {r}: step from the closed forms of residue {(r-1)%6}: {len(got)} constants, identical to the closed forms: {good}", flush=True)
        if not good:
            for key in sorted(set(got) | set(want), key=repr):
                if got.get(key) != want.get(key): print("    DIFF", key, got.get(key), want.get(key))
    # ---------------- S': the same symbolic steps at other representatives (sanity: only parity and residue matter) ----------------
    good = True
    for r in range(6):
        m = M0 + 60 + r
        got = symtable(gen.step(m, family(r - 1, m, 1 if m % 2 == 0 else 0), SymB(m)))
        want = {key: Form(*coef) for key, coef in closed_forms.CF[r].items()}
        good = good and set(got) == set(want) and all(got[key] == want[key] for key in want)
    ok = ok and good
    print(f"S': same result with the representatives m = {M0+60}..{M0+65}: {good}", flush=True)
    # ---------------- X: sanity check of the symbolic three-peg costs against h3walk at k = K0, K0+1 ----------------
    def num(x, k): return (x[2],) * (k - x[3]) + x[1]
    bad = 0; cnt = 0
    for (x, ev, y), f in list(MEMO.items()):
        for k in (Form.K0, Form.K0 + 1):
            xn = num(x, k); cnt += 1
            if h3walk.cost(xn, tuple((p, len(xn) - dl) for p, dl in ev), num(y, k)) != f.at(k): bad += 1
    ok = ok and bad == 0
    print(f"X: {cnt} evaluations of symbolic three-peg costs compared with h3walk: {bad} mismatches", flush=True)
    # ---------------- T: tower table ----------------
    Form.K0 = N0 + 1; MEMO.clear(); done = 0
    while WORKLIST:
        a, pegs, b = key = WORKLIST.pop(); A, C = TT[key]; n = N0
        basev = h3walk.cost((a,) * n, tuple((p, n) for p in pegs), (b,) * n)
        stepv = scost(mk((), a, 0), tuple((p, 0) for p in pegs), mk((), b, 0), force_peel=True)   # variable k = n >= N0 + 1
        good = basev == A * 2 ** n + C and stepv == Form(A, 0, C)
        ok = ok and good; done += 1
        if not good: print("    TOWER FORM FAILS", key, A, C, basev, stepv)
    print(f"T: {done} tower costs cost_n(T_a, events, T_b) = A*2^n + C: base n = {N0} and induction step for n >= {N0+1}: {ok}")
    for key in sorted(TT): print(f"      cost(T_{key[0]}, empty pegs {list(key[1])}, T_{key[2]}) = {TT[key][0]}*2^n + ({TT[key][1]})")
    # ---------------- B: base level ----------------
    levels = gen.run(M0 + 6)
    for m in range(M0, M0 + 7):
        tab = table(levels[m]); want = {key: Form(*coef).at(m // 2) for key, coef in closed_forms.CF[m % 6].items()}
        good = tab == want; ok = ok and good
        print(f"B: level {m}: gen.py (integers) equals the closed forms: {good}")
    # ---------------- R: candidates ----------------
    Form.K0 = (M0 + 1) // 2; good = True
    for r in range(6):
        be = Form(*closed_forms.CF[r][('beta',)]); ob = Form(*closed_forms.CF[r][('obj',)])
        sh = 1 if r % 2 == 0 else 0                          # r even: floor((m-1)/2) = k-1 ; and floor((m-2)/2) = k-1 always
        ob1 = cf_form(closed_forms.CF[(r - 1) % 6][('obj',)], sh); be2 = cf_form(closed_forms.CF[(r - 2) % 6][('beta',)], 1)
        # b_m = (c or d)_{m-1} + 2^{floor((m-1)/2)} ;  c_m = b_{m-2} + 2*2^k + 2^{k-1} - 1 (m = 2k+1) ; d_m = b_{m-2} + 3*2^{k-1} - 1 (m = 2k)
        good = good and be == ob1 + Form(Fr(1, 2 ** sh)) and ob == be2 + (Form(Fr(5, 2), 0, -1) if r % 2 else Form(Fr(3, 2), 0, -1))
    for m in range(M0 - 2, M0 + 7):
        a_, b_, c_, d_ = abcd(m)
        good = good and Form(*closed_forms.CF[m % 6][('beta',)]).at(m // 2) == b_ and Form(*closed_forms.CF[m % 6][('obj',)]).at(m // 2) == (c_ if m % 2 else d_)
    ok = ok and good
    print(f"R: closed forms of beta, obj satisfy the recursions of b, c (odd), d (even) and agree with them at m = {M0-2}..{M0+6}: {good}")
    print("CERTIFICATE", "OK" if ok else "FAILED")
