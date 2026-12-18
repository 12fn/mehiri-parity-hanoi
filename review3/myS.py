# Part S re-run with MY backend (my Form class, my symbolic costs from mysym.py); only gen.step and closed_forms.py are shared
# with gate3.  usage: python3 myS.py [K0]
import sys, functools
from fractions import Fraction as Fr
sys.path.insert(0, 'g')
import gen, closed_forms, mysym
K0 = int(sys.argv[1]) if len(sys.argv) > 1 else 15
mysym.K0 = K0
NC = [0]
@functools.total_ordering
class F3:
    __slots__ = ('v',)
    def __init__(s, a, b=0, c=0): s.v = (Fr(a), Fr(b), Fr(c))
    @staticmethod
    def of(x): return x if isinstance(x, F3) else F3(0, 0, x)
    def __add__(s, o): o = F3.of(o); return F3(*(p + q for p, q in zip(s.v, o.v)))
    __radd__ = __add__
    def __mul__(s, t): assert not isinstance(t, F3); return F3(*(p * t for p in s.v))
    __rmul__ = __mul__
    def __eq__(s, o): return s.v == F3.of(o).v
    def __hash__(s): return hash(s.v)
    def __lt__(s, o):
        NC[0] += 1
        o = F3.of(o); a, b, c = (q - p for p, q in zip(s.v, o.v))          # d = o - s ; want d > 0 for all k >= K0
        if (a, b, c) == (0, 0, 0): return False
        d0 = a * 2 ** K0 + b * K0 + c; inc0 = a * 2 ** K0 + b              # d(K0), d(K0+1) - d(K0); increments are a*2^k + b
        if a >= 0 and inc0 >= 0 and d0 > 0: return True                    # increasing from a positive value
        if a <= 0 and inc0 <= 0 and d0 < 0: return False                   # decreasing from a negative value: o < s
        raise Exception(f"undecided comparison {s.v} {o.v}")
class MyB:
    def __init__(s, m):
        k_minus = (2, 2) if m % 2 == 0 else (2, 1)       # class-X discs <= m-4: m=2k: k-2, k-2 ; m=2k+1: evens k-2, odds k-1
        s.e = k_minus; s.two_mu = F3(Fr(1, 2)) if m % 2 == 0 else F3(1)
        s.memo = {}
    def tower(s, X, j): return (j, s.e[X], ())
    def extend(s, a, ext): return mysym.nrm(a[0], a[1], a[2] + tuple(ext))
    def mir(s, a): return mysym.nrm(2 - a[0], a[1], tuple(2 - d for d in a[2]))
    def cost(s, x, ev, y):
        A, C = mysym.solve(x, list(ev), y, K0, s.memo); return F3(A, 0, C)
def fam(r, m):
    sh = 1 if m % 2 == 0 else 0; lvl = m - 1; e = (2, 2) if m % 2 == 0 else (2, 1); P = {'F': {}, 'SI': {}, 'SII': {}}; beta = None
    for key, (al, be, ga) in closed_forms.CF[r % 6].items():
        f = F3(al / 2 ** sh, be, ga - be * sh)             # k' = k - sh
        if key[0] == 'beta': beta = f; continue
        if key[0] == 'obj': continue
        nm, cond, (top, base), po = key
        X = lvl % 2 if nm in ('F', 'SI') else 1 - lvl % 2
        P[nm].setdefault(cond, []).append((f, (base, e[X] + len(top), tuple(top)), po))
    return P['F'], P['SI'], P['SII'], beta
allok = True
for r in range(6):
    m = 30 + r if r else 36
    F, SI, SII, beta, obj = gen.step(m, fam(r - 1, m), MyB(m))
    got = {('beta',): beta.v, ('obj',): obj.v}
    for nm, P in (('F', F), ('SI', SI), ('SII', SII)):
        for cond, lst in P.items():
            for kap, a, po in lst:
                key = (nm, cond, (a[2], a[0]), po); assert key not in got; got[key] = kap.v
    want = {key: tuple(coef) for key, coef in closed_forms.CF[r].items()}
    good = got == want; allok = allok and good
    print(f"my S, residue {r} (m = {m}, K0 = {K0}): {len(got)} constants, equal to closed forms: {good}", flush=True)
print("certified comparisons:", NC[0], " ALL:", allok)
