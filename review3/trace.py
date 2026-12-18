# m-uniformity of gen.step on the symbolic backend: the full trace (every cost call with arguments and result, every
# certified comparison) is compared between different m of the same residue; also heights of numeric anchors vs SymB.
import sys, os, hashlib
sys.path.insert(0, 'g')
src = open('g/cert.py').read().replace('if __name__ == "__main__":', 'def main():')
G = {'__name__': 'certmod', '__file__': os.path.abspath('g/cert.py')}
exec(compile(src, 'cert.py', 'exec'), G)
gen = G['gen']; Form = G['Form']; closed_forms = G['closed_forms']; SymB = G['SymB']
Form.K0 = 15
tr = []
osign = Form.sign
def sign(s): r = osign(s); tr.append(('s', s.key(), r)); return r
Form.sign = sign
ocost = SymB.cost
def cost(s, x, ev, y): r = ocost(s, x, ev, y); tr.append(('c', x, tuple(ev), y, r.key())); return r
SymB.cost = cost
def run(m):
    global tr
    tr = []; r = m % 6; G['MEMO'].clear()
    got = G['symtable'](gen.step(m, G['family'](r - 1, m, 1 if m % 2 == 0 else 0), SymB(m)))
    want = {key: Form(*coef) for key, coef in closed_forms.CF[r].items()}
    okk = set(got) == set(want) and all(got[k].key() == want[k].key() for k in want)
    return okk, len(tr), hashlib.sha256(repr(tr).encode()).hexdigest()[:16]
for r in range(6):
    res = [run(m) for m in (30 + r, 36 + r, 48 + r, 1002 + r)]
    print("residue", r, "m =", [30 + r, 36 + r, 48 + r, 1002 + r], res, "TRACES IDENTICAL:", len(set(res)) == 1 and res[0][0], flush=True)
