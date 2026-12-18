# Test: can optimal crossings between boundary states always be chosen among {anchors (pure below top r)} ∪ {x'} ∪ {y'} ?
from bnd import *
def is_anchor(t,r):
    b=t[:len(t)-r] if r>0 else t
    return len(set(b[0::2]))<=1 and len(set(b[1::2]))<=1
def step_restricted(lv,P,r):
    m=lv.m; prev=lv.prev; c=cls(m); N=lv.N; INF=10**12
    A=P[lv.par]                     # (N,Nprev) rows x'
    par=lv.par; top=lv.top
    G={j:prev.gidx[(c,j)] for j in (0,2)}
    An={j:np.array([i for i in G[j] if is_anchor(prev.states[i],r)]) for j in (0,2)}
    inG={j:np.zeros(prev.N,dtype=bool) for j in (0,2)}
    for j in (0,2): inG[j][G[j]]=True
    sep=prev.sep
    def via(j):    # (Nprev rows x', Nprev cols y') restricted crossing
        v=minplus(P[:,An[j]],P[An[j],:])
        v=np.where(inG[j][:,None],np.minimum(v,P),v)      # w = x'
        v=np.where(inG[j][None,:],np.minimum(v,P),v)      # w = y'
        return v
    VIA={j:via(j) for j in (0,2)}
    def firstset(j):   # matrix (Nprev, K) of d(x', z1) for z1 in anchors_j, plus self option handled separately
        return An[j]
    def gg(j1,j2):
        # z1 in An[j1] ∪ {x'}, z2 in An[j2] ∪ {y'}
        cand=[]
        T=minplus(P[:,An[j1]],P[np.ix_(An[j1],An[j2])])          # x'->z1->z2 anchors
        Tself=np.where(inG[j1][:,None],P[:,An[j2]],INF)          # z1=x'
        T=np.minimum(T,Tself)
        v=minplus(T,P[An[j2],:])
        # z2 = y'
        U=minplus(P[:,An[j1]],P[An[j1],:])                       # x'->z1->y'
        U=np.where(inG[j1][:,None],np.minimum(U,P),U)
        v=np.where(inG[j2][None,:],np.minimum(v,U),v)
        return v+1
    out=np.full((N,N),INF,dtype=np.int64)
    sepgate={j:P[:,sep][:,None]+1+VIA[j][sep,:][None,:] for j in (0,2)}
    gatesep={j:VIA[j][:,sep][:,None]+1+P[sep,:][None,:] for j in (0,2)}
    GG={}
    def gj(a,b):
        nj=a if b==1 else b
        return 2-nj
    for p in (0,1,2):
        ri=np.where(top==p)[0]
        if len(ri)==0: continue
        rp=par[ri]
        for q in (0,1,2):
            ci=np.where(top==q)[0]
            if len(ci)==0: continue
            cp=par[ci]
            if p==q: out[np.ix_(ri,ci)]=P[np.ix_(rp,cp)]; continue
            r3=3-p-q
            if {p,q}=={0,2}:
                dv=P[rp,sep][:,None]+1+P[sep,cp][None,:]
                key=(gj(p,1),gj(1,q))
                if key not in GG: GG[key]=gg(*key)
                tv=GG[key][np.ix_(rp,cp)]+1
            elif q==1:
                dv=VIA[gj(p,1)][np.ix_(rp,cp)]+1; tv=sepgate[gj(r3,1)][np.ix_(rp,cp)]+1
            else:
                dv=VIA[gj(1,q)][np.ix_(rp,cp)]+1; tv=gatesep[gj(1,r3)][np.ix_(rp,cp)]+1
            out[np.ix_(ri,ci)]=np.minimum(dv,tv)
    return out
if __name__=="__main__":
    M=int(sys.argv[1]); lv=build(M); D=exact_metric(lv,M)
    for r in (0,1,2):
        for m in range(2,M+1):
            R=step_restricted(lv[m],D[m-1],r); bad=int((R>D[m]).sum()); assert (R>=D[m]).all()
            if bad:
                i,k=np.unravel_index(np.argmax(R-D[m]),R.shape)
                eg=''.join(map(str,lv[m].states[i][::-1]))+'->'+''.join(map(str,lv[m].states[k][::-1]))
            print(f"r={r} m={m} pairs {lv[m].N**2} failing {bad} maxdiff {int((R-D[m]).max())}"+(f" eg {eg}" if bad else ""))
