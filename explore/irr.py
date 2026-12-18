# irreducible points ("anchors") of the r=0 relaxed profile V_m(s,.) on each gate family, w.r.t. the class-projection metric L
from bnd import *
M=int(sys.argv[1]); src=tuple(int(x) for x in sys.argv[2].split(',')) if len(sys.argv)>2 else (0,0)
lv=build(M)
types=[(po,pe) for po in range(3) for pe in range(3)]; SEP=types.index((1,1)); S=types.index(src)
V=np.zeros((9,1),dtype=np.int64)
show=lambda t:''.join(map(str,t[::-1]))
for m in range(1,M+1):
    l=lv[m]; rows_top=[pure(m,po,pe)[-1] for (po,pe) in types]
    V=step(l,V,np.arange(9),rows_top,l.prev.L,V[:,l.prev.sep],V[SEP,:])
    if m<M-1: continue
    for (c,j),G in sorted(l.gidx.items()):
        v=V[S,G]; Lg=l.L[np.ix_(G,G)].copy(); np.fill_diagonal(Lg,10**9)
        red=(v[:,None]+Lg).min(axis=0)       # best via another point
        irr=[i for i in range(len(G)) if v[i]<red[i]]
        viol=int((v>red).sum())
        print(f"m={m} gate(c={c},j={j}) size {len(G)}: irreducible {len(irr)}, non-Lipschitz points {viol}:",[(show(l.states[G[i]]),int(v[i])) for i in irr][:12])
