import os
# Layer C: generator profiles (gate3 gen.py, unmodified copy in g/) against my own BFS on every gate state.
import sys, itertools
sys.path.insert(0, 'g'); sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../scripts')))
import gen, mybfs
from candidates import abcd
M = int(sys.argv[1]); lv = gen.run(M)
def gate(m, c, j):
    # G_m(c,j): discs of class c on j, others in {j,1}
    free = [i for i in range(1, m + 1) if i % 2 != c]
    for ch in itertools.product((j, 1), repeat=len(free)):
        z = [j] * m
        for i, d in zip(free, ch): z[i - 1] = d
        yield tuple(z)
for m in range(int(sys.argv[2]) if len(sys.argv) > 2 else 1, M + 1):
    F, SI, SII, beta, obj = lv[m]
    d0 = mybfs.bfs(m, (0,) * m); ds = mybfs.bfs(m, (1,) * m)
    phi = m % 2; c = 1 - phi; res = []
    Bm = int(d0[mybfs.enc((1,) * m)]); a_, b_, c_, d_ = abcd(m)
    tm = tuple(1 if i % 2 == phi else 2 for i in range(1, m + 1)); Om = int(d0[mybfs.enc(tm)])
    # full objective values from BFS
    tc = tuple(1 if i % 2 else 2 for i in range(1, m + 1)); td = tuple(2 if i % 2 else 1 for i in range(1, m + 1))
    A, C, D = int(d0[mybfs.enc((2,) * m)]), int(d0[mybfs.enc(tc)]), int(d0[mybfs.enc(td)])
    assert (A, Bm, C, D) == (a_, b_, c_, d_), (m, A, Bm, C, D, abcd(m))
    assert beta <= Bm and obj <= Om, (m, beta, Bm, obj, Om)
    for nm, P, dist, gc, fc in (('F', F, d0, c, phi), ('SI', SI, ds, c, phi), ('SII', SII, ds, phi, c)):
        n = 0; tight = 0; slack = 10 ** 9
        for z in gate(m, gc, 2):
            lb = gen.evalprof(P, m, fc, z); tr = int(dist[mybfs.enc(z)]); n += 1
            if lb > tr: print("VIOLATION", nm, m, z, lb, tr); sys.exit(1)
            tight += lb == tr; slack = min(slack, tr - lb)
        res.append(f"{nm}:{n} states, tight {tight}")
    print(f"m={m} ABCD(BFS)==abcd; beta={beta} B={Bm} obj={obj} true={Om} | " + "; ".join(res), flush=True)
print("NO VIOLATION up to", M)
