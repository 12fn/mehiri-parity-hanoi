# mutation harness: runs cert.py's main with one mutation applied (review3 only)
import sys, os, random
from fractions import Fraction as Fr
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert.py')).read()
src = src.replace('if __name__ == "__main__":', 'def main():')
G = {'__name__': 'certmod', '__file__': os.path.abspath(__file__)}
exec(compile(src, 'cert.py', 'exec'), G)
closed_forms = G['closed_forms']; gen = G['gen']; CF = closed_forms.CF
mut = sys.argv[1]; arg = sys.argv[2:] 
def anchors(r): return sorted([k for k in CF[r] if k[0] not in ('beta', 'obj')], key=repr)
if mut == 'none': pass
elif mut == 'gamma1':            # one constant, one residue
    r = int(arg[0]); ks = sorted(CF[r], key=repr); k = ks[int(arg[1]) % len(ks)]; a, b, c = CF[r][k]; CF[r][k] = (a, b, c + 1); print("MUT", r, k)
elif mut == 'gamma_par':         # same key, all residues of that parity
    r = int(arg[0]); ks = sorted(CF[r], key=repr); k = ks[int(arg[1]) % len(ks)]; d = Fr(arg[2]) if len(arg) > 2 else 1
    for rr in (r % 2, r % 2 + 2, r % 2 + 4): a, b, c = CF[rr][k]; CF[rr][k] = (a, b, c + d)
    print("MUT", k)
elif mut == 'alpha_eps':
    r = int(arg[0]); ks = sorted(CF[r], key=repr); k = ks[int(arg[1]) % len(ks)]; a, b, c = CF[r][k]; CF[r][k] = (a + Fr(1, 2 ** 40), b, c); print("MUT", r, k)
elif mut == 'dropevent':         # drop last event of an anchor with events, all residues of the parity
    r = int(arg[0]); ks = [k for k in anchors(r) if k[3]]; k = ks[int(arg[1]) % len(ks)]; k2 = k[:3] + (k[3][:-1],)
    for rr in (r % 2, r % 2 + 2, r % 2 + 4):
        v = CF[rr].pop(k)
        if k2 not in CF[rr]: CF[rr][k2] = v
    print("MUT", k, '->', k2)
elif mut == 'flipevent':         # change peg of the last event
    r = int(arg[0]); ks = [k for k in anchors(r) if k[3]]; k = ks[int(arg[1]) % len(ks)]; p, dl = k[3][-1]; k2 = k[:3] + (k[3][:-1] + ((1 if p != 1 else 0, dl),),)
    for rr in (r % 2, r % 2 + 2, r % 2 + 4): CF[rr][k2] = CF[rr].pop(k)
    print("MUT", k, '->', k2)
elif mut == 'allshift':          # add a constant to every F constant + beta + obj in all residues (uniform shift)
    for rr in range(6):
        for k in CF[rr]:
            if k[0] in ('F', 'beta', 'obj'): a, b, c = CF[rr][k]; CF[rr][k] = (a, b, c + 1)
elif mut in ('towerC', 'towerA', 'towerCm', 'towerAm'):
    orig = G['tower_form']; target = (int(arg[0]), tuple(int(x) for x in arg[1].split(',') if x), int(arg[2]))
    def tf(a, pegs, b):
        key = (a, pegs, b); fresh = key not in G['TT']; res = orig(a, pegs, b)
        if fresh and key == target:
            A, C = res
            G['TT'][key] = {'towerC': (A, C + 1), 'towerCm': (A, C - 1), 'towerA': (A + Fr(1, 64), C - 1), 'towerAm': (A - Fr(1, 64), C + 1)}[mut]
            print("MUT tower", key, G['TT'][key])
        return G['TT'][key]
    G['tower_form'] = tf
elif mut == 'heights':
    cls_ = G['SymB']; old = cls_.__init__
    def init(s, m): old(s, m); s.e = (2, 1) if m % 2 == 0 else (2, 2)
    cls_.__init__ = init
elif mut in ('twomu_m1', 'twomu_half', 'twomu_zero'):
    cls_ = G['SymB']; old = cls_.__init__
    def init(s, m):
        old(s, m); s.two_mu = {'twomu_m1': s.two_mu - 1, 'twomu_half': s.two_mu * Fr(1, 2), 'twomu_zero': G['Form'](0)}[mut]
    cls_.__init__ = init
elif mut == 'twomu':
    cls_ = G['SymB']; old = cls_.__init__
    def init(s, m): old(s, m); s.two_mu = s.two_mu + 1
    cls_.__init__ = init
elif mut == 'K0':
    G['M0'] = int(arg[0])
else: raise SystemExit("unknown")
try: G['main']()
except Exception as ex: print("EXCEPTION", type(ex).__name__, str(ex)[:200])
