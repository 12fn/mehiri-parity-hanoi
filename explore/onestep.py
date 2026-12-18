# one-step test: first legs exact (pure source), second legs LB_r; compare with exact profile on all boundary targets.
from bnd import *
M=int(sys.argv[1]); RMAX=int(sys.argv[2]); lv=build(M); D=exact_metric(lv,M)
types=[(po,pe) for po in range(3) for pe in range(3) if not (po!=pe and po!=1 and pe!=1)]   # pure states that lie in the boundary
LB=[[lv[m].L for m in range(M+1)]]
for r in range(1,RMAX+1):
    cur=[np.zeros((1,1),dtype=np.int64)]
    for m in range(1,M+1):
        P=LB[r-1][m-1]; l=lv[m]
        cur.append(np.maximum(step(l,P,l.par,l.top,P,P[:,l.prev.sep],P[l.prev.sep,:]),l.L))
    LB.append(cur)
show=lambda t:''.join(map(str,t[::-1]))
for r in range(RMAX+1):
    for m in range(max(2,M-3),M+1):
        l=lv[m]; pv=l.prev
        rowsA=np.array([pv.idx[pure(m-1,po,pe)] for po,pe in types]); A=D[m-1][rowsA]
        rows_top=[pure(m,po,pe)[-1] for po,pe in types]
        W=step(l,A,np.arange(len(types)),rows_top,LB[r][m-1],A[:,pv.sep],D[m-1][pv.sep,:])
        T=D[m][[l.idx[pure(m,po,pe)] for po,pe in types]]
        assert (W<=T).all(); bad=(W<T)
        msg=""
        if bad.any():
            i,k=np.unravel_index(np.argmax(T-W),T.shape); msg=f" worst: source {types[i]} target {show(l.states[k])} true {T[i,k]} bound {W[i,k]}"
        print(f"r={r} m={m}: pairs {T.size} deficient {int(bad.sum())} max deficit {int((T-W).max())}{msg}")
