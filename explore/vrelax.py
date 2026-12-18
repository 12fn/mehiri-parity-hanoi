# V-relaxation: rigorous lower bound V(s,t) <= d(s,t) for s pure, t in gates/pure, by top-disc recursion,
# using after-crossing leg bound LB = max(L, V(pure side)).
import sys, itertools, functools, numpy as np
from hanoi3 import allpairs
from lib import conj
sys.setrecursionlimit(10000)
def cls(i): return i%2            # disc i (1-based): 1 = odd, 0 = even
def pure(m,po,pe): return tuple(po if cls(i)==1 else pe for i in range(1,m+1))
def code(t):  # (odd code, even code)
    o=t[0::2]; e=t[1::2]
    return sum(d*3**i for i,d in enumerate(o)), sum(d*3**i for i,d in enumerate(e))
def Lfun(x,y):
    m=len(x)
    if m==0: return 0
    xo,xe=code(x); yo,ye=code(y); ko=(m+1)//2; ke=m//2
    return int(allpairs(ko)[xo,yo])+(int(allpairs(ke)[xe,ye]) if ke else 0)
@functools.lru_cache(None)
def gate(m,c,j):
    """states of m discs: class c all on N_j, other class each on N_j or own parity peg. returns list of tuples"""
    free=[i for i in range(1,m+1) if cls(i)!=c]
    out=[]
    for ch in itertools.product([j,1],repeat=len(free)):
        y=[j]*m
        for i,v in zip(free,ch): y[i-1]=v
        out.append(tuple(y))
    return out
@functools.lru_cache(None)
def gate_codes(m,c,j):
    g=gate(m,c,j); a=np.array([code(z) for z in g],dtype=np.int64).reshape(len(g),2); return a[:,0],a[:,1]
def Lvec(m,c,j,t):
    """L(z,t) for all z in gate(m,c,j)"""
    if m==0: return np.zeros(1,dtype=np.int64)
    zo,ze=gate_codes(m,c,j); to,te=code(t); ko=(m+1)//2; ke=m//2
    r=allpairs(ko)[zo,to].astype(np.int64)
    if ke: r=r+allpairs(ke)[ze,te]
    return r
def ispure(t):
    return len(set(t[0::2]))<=1 and len(set(t[1::2]))<=1
def ptype(t):
    return (t[0] if len(t)>=1 else 0, t[1] if len(t)>=2 else 0)
@functools.lru_cache(None)
def Vvec(m,po,pe,c,j):
    return np.array([V(m,po,pe,z) for z in gate(m,c,j)],dtype=np.int64)
@functools.lru_cache(None)
def LBvec(m,c,j,t):
    """lower bound on d(z,t) for all z in gate(m,c,j)"""
    r=Lvec(m,c,j,t)
    if ispure(t):
        po,pe=ptype(t); r=np.maximum(r,Vvec(m,po,pe,c,j))
    r=r.copy()
    for i,z in enumerate(gate(m,c,j)):
        if ispure(z):
            zo,ze=ptype(z); r[i]=max(r[i],V(m,zo,ze,t))
    return r
@functools.lru_cache(None)
def V(m,po,pe,t):
    if m==0: return 0
    s=pure(m,po,pe); p=s[-1]; q=t[-1]; t1=t[:-1]
    if p==q: return V(m-1,po,pe,t1)
    c=cls(m); r=3-p-q; sep=pure(m-1,1,1)
    def cross(a,b):   # gate descriptor for move a->b of disc m
        if {a,b}=={0,2}: return None
        nj=a if b==1 else b
        return (c,2-nj)
    best=None
    # direct
    g=cross(p,q)
    if g is None: val=V(m-1,po,pe,sep)+1+V(m-1,1,1,t1)
    else: val=int((Vvec(m-1,po,pe,*g)+LBvec(m-1,g[0],g[1],t1)).min())+1
    best=val
    # detour p->r->q
    g1=cross(p,r); g2=cross(r,q)
    if g1 is None:      # sep then big gate
        val=V(m-1,po,pe,sep)+1+int((Vvec(m-1,1,1,*g2)+LBvec(m-1,g2[0],g2[1],t1)).min())+1
    elif g2 is None:    # big gate then sep
        val=int((Vvec(m-1,po,pe,*g1)+Vvec(m-1,1,1,*g1)).min())+1+1+V(m-1,1,1,t1)
    else:
        # both big: min over z1,z2 of V(s',z1)+L(z1,z2)+LB(z2,t1)
        a=Vvec(m-1,po,pe,*g1); b=LBvec(m-1,g2[0],g2[1],t1); Z2=gate(m-1,*g2)
        x=np.array([int((a+LBvec(m-1,g1[0],g1[1],z2)).min()) for z2 in Z2],dtype=np.int64)
        val=int((x+b).min())+2
    return min(best,val)
if __name__=="__main__":
    N=int(sys.argv[1])
    for n in range(1,N+1):
        tg=[pure(n,2,2),pure(n,1,1),pure(n,1,2),pure(n,2,1)]
        v=[V(n,0,0,t) for t in tg]
        print(n,v,conj(n),'OK' if tuple(v)==conj(n) else 'GAP',flush=True)
