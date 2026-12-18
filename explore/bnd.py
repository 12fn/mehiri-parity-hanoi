# Boundary machinery: exact metric on the boundary family ∂_m, lookahead bounds LB_r, and V-relaxation with LB_r second legs.
import sys, itertools, functools, numpy as np
from hanoi3 import allpairs
from lib import conj
def cls(i): return i%2
def pure(m,po,pe): return tuple(po if cls(i)==1 else pe for i in range(1,m+1))
def code(t):
    o=t[0::2]; e=t[1::2]
    return sum(d*3**i for i,d in enumerate(o)), sum(d*3**i for i,d in enumerate(e))
@functools.lru_cache(None)
def gate(m,c,j):
    free=[i for i in range(1,m+1) if cls(i)!=c]; out=[]
    for ch in itertools.product([j,1],repeat=len(free)):
        y=[j]*m
        for i,v in zip(free,ch): y[i-1]=v
        out.append(tuple(y))
    return out
class Level:
    def __init__(s,m,prev):
        s.m=m; st=[]; seen={}
        def add(t):
            if t not in seen: seen[t]=len(st); st.append(t)
        add(pure(m,1,1))
        for c in (0,1):
            for j in (0,2):
                for t in gate(m,c,j): add(t)
        s.states=st; s.idx=seen; s.N=len(st); s.sep=seen[pure(m,1,1)]
        s.gidx={(c,j):np.array([seen[t] for t in gate(m,c,j)]) for c in (0,1) for j in (0,2)}
        s.top=np.array([t[-1] if m else 0 for t in st])
        s.par=np.array([prev.idx[t[:-1]] for t in st]) if m>0 else None
        if m>0:
            from h3fast import pair
            co=np.array([code(t) for t in st]).reshape(len(st),2); ko=(m+1)//2; ke=m//2
            def blk(col,k):
                u,inv=np.unique(co[:,col],return_inverse=True); Dm=pair(u,u,k); return Dm[np.ix_(inv,inv)]
            L=blk(0,ko)
            if ke: L=L+blk(1,ke)
            s.L=L
        else: s.L=np.zeros((1,1),dtype=np.int64)
def minplus(A,B):
    # A: (a,k), B: (k,b) -> (a,b) min_k A+B ; chunked
    out=np.empty((A.shape[0],B.shape[1]),dtype=np.int64)
    ch=max(1,int(2e7//(A.shape[1]*B.shape[1]+1)))
    for i in range(0,A.shape[0],ch):
        out[i:i+ch]=(A[i:i+ch,:,None]+B[None,:,:]).min(axis=1)
    return out
def step(lv,legA,rowsA_par,rows_top,legB,sepA,sepB,want_detail=False):
    """Generic top-disc recursion at level lv.m.
    rows: abstract sources with top digit rows_top[i] and restriction row index rowsA_par[i] into legA (rows of legA, columns ∂_{m-1}).
    legB: (∂_{m-1} x ∂_{m-1}) second-leg matrix.  sepA: vector legA[:,sep] (first leg to sep) ; sepB: vector over ∂_{m-1} = bound for d(sep,y').
    returns matrix (rows x ∂_m)."""
    m=lv.m; prev=lv.prev; c=cls(m); N=lv.N; R=len(rows_top)
    out=np.empty((R,N),dtype=np.int64); INF=10**12
    colpar=lv.par; coltop=lv.top
    A=legA[rowsA_par]            # (R, Nprev)
    G={j:prev.gidx[(c,j)] for j in (0,2)}
    # via gate j: first leg to gate j then second leg to y'
    via={j:minplus(A[:,G[j]],legB[G[j],:]) for j in (0,2)}       # (R,Nprev): min_z A[x',z]+B[z,y']
    sepfirst=sepA[rowsA_par]                                      # (R,)
    viasep=sepfirst[:,None]+sepB[None,:]                          # (R,Nprev)
    # compound: sep then gate j:  sepfirst + 1 + min_z sepB[z] + B[z,y']
    sepgate={j:sepfirst[:,None]+1+(sepB[G[j]][:,None]+legB[G[j],:]).min(axis=0)[None,:] for j in (0,2)}
    # gate j then sep: min_z A[x',z]+ sepB[z]  (d(z,sep) bound, symmetric) + 1 + sepB[y']
    gatesep={j:(A[:,G[j]]+sepB[G[j]][None,:]).min(axis=1)[:,None]+1+sepB[None,:] for j in (0,2)}
    # gate j1 then gate j2: min_{z1,z2} A[x',z1]+B[z1,z2]+1+B[z2,y']
    def gg(j1,j2):
        T=minplus(A[:,G[j1]],legB[np.ix_(G[j1],G[j2])])           # (R,|G2|)
        return minplus(T,legB[G[j2],:])+1
    GG={}
    for i in range(R):
        pass
    res=np.full((R,N),INF,dtype=np.int64)
    direct=np.full((R,N),INF,dtype=np.int64); detour=np.full((R,N),INF,dtype=np.int64)
    for p in (0,1,2):
        ri=np.where(np.asarray(rows_top)==p)[0]
        if len(ri)==0: continue
        for q in (0,1,2):
            ci=np.where(coltop==q)[0]
            if len(ci)==0: continue
            cp=colpar[ci]
            if p==q:
                direct[np.ix_(ri,ci)]=A[np.ix_(ri,cp)]; continue
            # gate for move a<->b (a or b = 1): same class on the other neutral peg
            def gj(a,b):
                nj=a if b==1 else b
                return 2-nj
            r=3-p-q
            if {p,q}=={0,2}:
                dv=viasep[np.ix_(ri,cp)]+1
                j1=gj(p,1); j2=gj(1,q)
                if (j1,j2) not in GG: GG[(j1,j2)]=gg(j1,j2)
                tv=GG[(j1,j2)][np.ix_(ri,cp)]+1
            elif q==1:      # p in {0,2} -> P ; detour p -> r(neutral) -> P : sep then gate
                dv=via[gj(p,1)][np.ix_(ri,cp)]+1
                tv=sepgate[gj(r,1)][np.ix_(ri,cp)]+1
            else:           # p==1 -> q neutral ; detour P -> r -> q : gate then sep
                dv=via[gj(1,q)][np.ix_(ri,cp)]+1
                tv=gatesep[gj(1,r)][np.ix_(ri,cp)]+1
            direct[np.ix_(ri,ci)]=dv; detour[np.ix_(ri,ci)]=tv
    res=np.minimum(direct,detour)
    if want_detail: return res,direct,detour
    return res
def build(M):
    lv=[None]*(M+1); lv[0]=Level(0,None); lv[0].prev=None
    for m in range(1,M+1):
        lv[m]=Level(m,lv[m-1]); lv[m].prev=lv[m-1]
    return lv
def exact_metric(lv,M):
    D=[np.zeros((1,1),dtype=np.int64)]
    for m in range(1,M+1):
        P=D[m-1]; l=lv[m]
        D.append(step(l,P,l.par,l.top,P,P[:,l.prev.sep],P[l.prev.sep,:]))
    return D
if __name__=="__main__":
    M=int(sys.argv[1]); lv=build(M); D=exact_metric(lv,M)
    for m in range(1,M+1):
        l=lv[m]; s=l.idx[pure(m,0,0)]
        v=tuple(int(D[m][s,l.idx[t]]) for t in (pure(m,2,2),pure(m,1,1),pure(m,1,2),pure(m,2,1)))
        print(m,l.N,v,conj(m),'OK' if v==conj(m) else 'MISMATCH',flush=True)
