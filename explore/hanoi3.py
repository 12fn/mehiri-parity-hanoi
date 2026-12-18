import numpy as np, functools
from collections import deque
@functools.lru_cache(None)
def allpairs(k):
    N=3**k; D=np.zeros((N,N),dtype=np.int32)
    def nb(v):
        s=[(v//3**i)%3 for i in range(k)]; top={}
        for i in range(k): top.setdefault(s[i],i)
        out=[]
        for p,i in top.items():
            for g in range(3):
                if g!=p and not (g in top and top[g]<i): out.append(v+(g-p)*3**i)
        return out
    NB=[nb(v) for v in range(N)]
    for s in range(N):
        dist=[-1]*N; dist[s]=0; dq=deque([s])
        while dq:
            u=dq.popleft()
            for w in NB[u]:
                if dist[w]<0: dist[w]=dist[u]+1; dq.append(w)
        D[s]=dist
    return D
def split(digs):
    # digs: list for discs 1..m (index 0 = disc 1). returns (odd code, even code)
    o=digs[0::2]; e=digs[1::2]
    return sum(d*3**i for i,d in enumerate(o)), sum(d*3**i for i,d in enumerate(e))
def L(x,y):
    xo,xe=split(x); yo,ye=split(y); ko=(len(x)+1)//2; ke=len(x)//2
    return int(allpairs(ko)[xo,yo])+(int(allpairs(ke)[xe,ye]) if ke else 0)
