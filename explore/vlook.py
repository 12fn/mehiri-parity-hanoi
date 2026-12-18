from bnd import *
M=int(sys.argv[1]); RMAX=int(sys.argv[2]); lv=build(M)
types=[(po,pe) for po in range(3) for pe in range(3)]; SEP=types.index((1,1))
# LB[r][m]
LB=[[lv[m].L for m in range(M+1)]]
for r in range(1,RMAX+1):
    cur=[np.zeros((1,1),dtype=np.int64)]
    for m in range(1,M+1):
        P=LB[r-1][m-1]; l=lv[m]
        cur.append(np.maximum(step(l,P,l.par,l.top,P,P[:,l.prev.sep],P[l.prev.sep,:]),l.L))
    LB.append(cur)
for r in range(RMAX+1):
    V=np.zeros((9,1),dtype=np.int64); line=[]
    for m in range(1,M+1):
        l=lv[m]; rows_top=[pure(m,po,pe)[-1] for (po,pe) in types]
        V=step(l,V,np.arange(9),rows_top,LB[r][m-1],V[:,l.prev.sep],V[SEP,:])
        v=tuple(int(V[0,l.idx[t]]) for t in (pure(m,2,2),pure(m,1,1),pure(m,1,2),pure(m,2,1)))
        line.append(tuple(a-b for a,b in zip(conj(m),v)))
    print('lookahead r=%d: gaps (conj - V) for n=1..%d:'%(r,M),[g for g in line])
