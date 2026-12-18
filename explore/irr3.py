# L-irreducible anchors of the look-ahead-r relaxed profile V^{(r)}_m(s,.) on each gate family; constants vs true distances
from bnd import *
M=int(sys.argv[1]); R=int(sys.argv[2]); lv=build(M); D=exact_metric(lv,M)
types=[(po,pe) for po in range(3) for pe in range(3)]; SEP=types.index((1,1))
LB=[lv[m].L for m in range(M+1)]
for r in range(1,R+1):
    cur=[np.zeros((1,1),dtype=np.int64)]
    for m in range(1,M+1):
        P=LB[m-1]; l=lv[m]
        cur.append(np.maximum(step(l,P,l.par,l.top,P,P[:,l.prev.sep],P[l.prev.sep,:]),l.L))
    LB=cur
V=np.zeros((9,1),dtype=np.int64)
show=lambda t:''.join(map(str,t[::-1]))
want=[tuple(int(x) for x in a.split(',')) for a in sys.argv[3:]] or [(0,0)]
for m in range(1,M+1):
    l=lv[m]; rows_top=[pure(m,po,pe)[-1] for (po,pe) in types]
    V=step(l,V,np.arange(9),rows_top,LB[m-1],V[:,l.prev.sep],V[SEP,:])
    if m<M-1: continue
    for src in want:
        S=types.index(src); si=l.idx.get(pure(m,*src))
        for (c,j),G in sorted(l.gidx.items()):
            v=V[S,G]; Lg=l.L[np.ix_(G,G)].copy(); np.fill_diagonal(Lg,10**9)
            red=(v[:,None]+Lg).min(axis=0); irr=[i for i in range(len(G)) if v[i]<red[i]]
            tr=D[m][si,G] if si is not None else None
            defi=int((tr-v).max()) if tr is not None else -1
            print(f"m={m} src={src} gate(c={c},j={j}) |G|={len(G)} maxdeficit(true-V)={defi} nonLip={int((v>red).sum())} anchors:",[(show(l.states[G[i]]),int(v[i]),int(tr[i]) if tr is not None else None) for i in irr][:10])
