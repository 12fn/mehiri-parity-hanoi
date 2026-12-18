# instrumented S run: which costs does the symbolic step call; any numeric fallback?
import sys, os
sys.path.insert(0, 'g')
src = open('g/cert.py').read().replace('if __name__ == "__main__":', 'def main():')
G = {'__name__': 'certmod', '__file__': os.path.abspath('g/cert.py')}
exec(compile(src, 'cert.py', 'exec'), G)
gen = G['gen']; h3walk = G['h3walk']; Form = G['Form']; closed_forms = G['closed_forms']
calls = []; orig = h3walk.cost
def logged(x, ev, y): calls.append((len(x), x[0] if x else None, ev)); return orig(x, ev, y)
h3walk.cost = logged
# count comparisons
ncmp = [0]; osign = Form.sign
def sign(s): ncmp[0] += 1; return osign(s)
Form.sign = sign
allcalls = {}; oscost = G['scost']
def scost(x, ev, y, force_peel=False):
    r = oscost(x, ev, y, force_peel); allcalls[(x, tuple(ev), y)] = r; return r
G['scost'] = scost
K0 = int(sys.argv[1]) if len(sys.argv) > 1 else 15
Form.K0 = K0; M0 = 30
minmargin = None
for r in range(6):
    m = M0 + 6 + r
    got = G['symtable'](gen.step(m, G['family'](r - 1, m, 1 if m % 2 == 0 else 0), G['SymB'](m)))
    want = {key: Form(*coef) for key, coef in closed_forms.CF[r].items()}
    print("residue", r, set(got) == set(want) and all(got[k] == want[k] for k in want))
print("Form.sign calls:", ncmp[0])
print("h3walk.cost calls during S:", len(calls), "distinct heights:", sorted(set(c[0] for c in calls)))
print("distinct scost calls (top level from gen + recursive):", len(allcalls), " MEMO:", len(G['MEMO']), " TT:", len(G['TT']))
dl = [(x, ev, y) for (x, ev, y) in allcalls if any(d for _, d in ev)]
print("scost calls with an event delta > 0:", len(dl))
es = sorted(set(x[3] for (x, ev, y) in allcalls)); print("values of e (tower height k - e):", es, " tops lengths:", sorted(set(len(x[1]) for (x, ev, y) in allcalls) | set(len(y[1]) for (x, ev, y) in allcalls)))
h3walk.cost = orig
def num(x, k): return (x[2],) * (k - x[3]) + x[1]
bad = 0; cnt = 0
for (x, ev, y), f in allcalls.items():
    for k in range(K0, K0 + 5):
        xn = num(x, k); cnt += 1
        if orig(xn, tuple((p, len(xn) - d) for p, d in ev), num(y, k)) != f.at(k): bad += 1; print("MISMATCH", x, ev, y, k)
print(f"all {len(allcalls)} symbolic cost calls vs h3walk at k = {K0}..{K0+4}: {cnt} evaluations, {bad} mismatches")
import pickle; pickle.dump({k: v.key() for k, v in allcalls.items()}, open('scost_calls.pkl', 'wb'))
