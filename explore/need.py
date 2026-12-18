# Need propagation for the V∘LB_R relaxation: which lower-bound facts "V_m(pure i, y) >= N" (not implied by class projection L)
# are required, level by level, to certify the top-level targets b,c,d at level n.
from bnd import *
from h3fast import pair
n=int(sys.argv[1]); R=int(sys.argv[2]); lv=build(n)
types=[(po,pe) for po in range(3) for pe in range(3)]; SEP=types.index((1,1))
LB=[lv[m].L for m in range(n+1)]
for r in range(1,R+1):
    cur=[np.zeros((1,1),dtype=np.int64)]
    for m in range(1,n+1):
        P=LB[m-1]; l=lv[m]
        cur.append(np.maximum(step(l,P,l.par,l.top,P,P[:,l.prev.sep],P[l.prev.sep,:]),l.L))
    LB=cur
V=[np.zeros((9,1),dtype=np.int64)]
for m in range(1,n+1):
    l=lv[m]; rows_top=[pure(m,po,pe)[-1] for (po,pe) in types]
    V.append(step(l,V[-1],np.arange(9),rows_top,LB[m-1],V[-1][:,l.prev.sep],V[-1][SEP,:]))
def Lpure(m):
    l=lv[m]; out=np.zeros((9,l.N),dtype=np.int64)
    co=np.array([code(t) for t in l.states]); ko=(m+1)//2; ke=m//2
    for i,(po,pe) in enumerate(types):
        a=code(pure(m,po,pe))
        out[i]=pair([a[0]],co[:,0],ko)[0]+(pair([a[1]],co[:,1],ke)[0] if ke else 0)
    return out
show=lambda t:''.join(map(str,t[::-1]))
NEG=-10**9
need=np.full((9,lv[n].N),NEG,dtype=np.int64)
for t in (pure(n,1,1),pure(n,1,2),pure(n,2,1)): need[0,lv[n].idx[t]]=V[n][0,lv[n].idx[t]]
def gj(a,b):
    nj=a if b==1 else b
    return 2-nj
for m in range(n,0,-1):
    l=lv[m]; pv=l.prev; Lp=Lpure(m); c=cls(m)
    nt=np.argwhere(need>Lp)
    tight=int((need[need>Lp]==V[m][need>Lp]).sum())
    assert (need<=V[m]).all()
    byrow={types[i]:int((need[i]>Lp[i]).sum()) for i in range(9) if (need[i]>Lp[i]).any()}
    print(f"level {m}: |boundary|={l.N} nontrivial needed facts={len(nt)} (tight {tight}) by source {byrow}",flush=True)
    if len(sys.argv)>3 and m>=int(sys.argv[3]):
        for i,y in nt:
            if need[i,y]==V[m][i,y]: print("     ",types[i],show(l.states[y]),"need",int(need[i,y]),"V",int(V[m][i,y]),"L",int(Lp[i,y]))
    if m==1: break
    A=V[m-1]; B=LB[m-1]; sepB=A[SEP,:]; nxt=np.full((9,pv.N),NEG,dtype=np.int64)
    G={j:pv.gidx[(c,j)] for j in (0,2)}
    def up(i,cols,vals): nxt[i,cols]=np.maximum(nxt[i,cols],vals)
    for i,y in nt:
        N=int(need[i,y]); p=pure(m,*types[i])[-1]; q=int(l.top[y]); yp=int(l.par[y])
        if p==q: up(i,yp,N); continue
        r=3-p-q
        if {p,q}=={0,2}:
            up(i,pv.sep,N-1-sepB[yp]); up(SEP,yp,N-1-A[i,pv.sep])
            j1=gj(p,1); j2=gj(1,q)
            T=(B[np.ix_(G[j1],G[j2])]+B[G[j2],yp][None,:]).min(axis=1)
            up(i,G[j1],N-2-T)
        elif q==1:
            j=gj(p,1); up(i,G[j],N-1-B[G[j],yp])
            j=gj(r,1); T=(sepB[G[j]]+B[G[j],yp])
            up(i,pv.sep,N-2-T.min()); up(SEP,G[j],N-2-A[i,pv.sep]-B[G[j],yp])
        else:
            j=gj(1,q); up(i,G[j],N-1-B[G[j],yp])
            j=gj(1,r); up(i,G[j],N-2-sepB[yp]-sepB[G[j]]); up(SEP,G[j],N-2-sepB[yp]-A[i,G[j]]); up(SEP,yp,N-2-(A[i,G[j]]+sepB[G[j]]).min())
    need=nxt
