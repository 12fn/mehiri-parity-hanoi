# Anchor system: rigorous lower bounds  d(0^m,z) >= min_a kap_a + d3(a, z_free),  d(sep_m,z) >= min_a sig_a + d3(a, z_free)
# for z in G_m(c,2) (class-c discs all on N2, free class in {N2,P}); anchors a are configurations of the free class.
import sys, functools
from h3fast import pair
import numpy as np
def code(t): return sum(d*3**i for i,d in enumerate(t))
@functools.lru_cache(None)
def d3(x,y):
    if len(x)==0: return 0
    return int(pair([code(x)],[code(y)],len(x))[0,0])
def mir(a): return tuple(2-d for d in a)
def prune(dic):
    items=sorted(dic.items(),key=lambda kv:kv[1]); keep=[]
    for a,k in items:
        if not any(k2+d3(a2,a)<=k for a2,k2 in keep): keep.append((a,k))
    return dict(keep)
def add(dic,a,k):
    if a not in dic or dic[a]>k: dic[a]=k
def build(M,verbose=False):
    FA=[{0:{():0},1:{():0}}]; SA=[{0:{():0},1:{():0}}]; beta=[0]
    for m in range(1,M+1):
        cp=m%2; mu={x:len([i for i in range(1,m) if i%2==x]) for x in (0,1)}
        T=lambda j,x: (j,)*mu[x]
        F={}; S={}
        for c in (0,1):
            f={}; s={}
            if c==cp:
                for a,sg in SA[m-1][c].items(): add(f,a,beta[m-1]+1+sg)
                for a,k in FA[m-1][c].items(): add(f,a,k+2**(mu[c]+1))
                smin=min(SA[m-1][c].values())
                for a,sg in SA[m-1][c].items():
                    add(s,mir(a),sg+2**mu[c]); add(s,a,sg+2+2*smin)
            else:
                fl=2**(mu[c]-1) if mu[c]>=1 else 0
                for a,sg in SA[m-1][c].items(): add(f,a+(2,),beta[m-1]+1+sg)
                for b,k in FA[m-1][cp].items():
                    add(f,T(0,cp)+(2,),k+max(d3(b,T(2,c)),fl)+2**mu[cp]+1)
                    add(f,T(2,cp)+(1,),k+d3(b,T(2,c))+1)
                smin=min(SA[m-1][cp].values())
                for b,sg in SA[m-1][cp].items():
                    add(f,T(0,cp)+(1,),beta[m-1]+2+sg+max(d3(mir(b),T(2,c)),fl))
                    add(s,T(0,cp)+(2,),sg+max(d3(mir(b),T(2,c)),fl)+1)
                for a,sg in SA[m-1][c].items():
                    add(s,a+(1,),sg); add(s,a+(2,),sg+2+2*smin)
            F[c]=prune(f); S[c]=prune(s)
        c=1-cp
        bdir=min(k+d3(b,T(1,c)) for b,k in FA[m-1][cp].items())+2**mu[cp]
        bdet=beta[m-1]+2+2*min(SA[m-1][cp].values())
        beta.append(min(bdir,bdet)); FA.append(F); SA.append(S)
    return FA,SA,beta
def bound(dic,zfree): return min(k+d3(a,zfree) for a,k in dic.items())
def deta(FA,n):
    """lower bound for Det_a(n): 2 + min_{z1 in G(c,2), z2 in G(c,0)} d(0,z1)+L(z1,z2)+d(z2,2^m),  m=n-1, c=class(n)"""
    m=n-1; c=n%2; kc=len([i for i in range(1,m+1) if i%2==c])
    best=min(k1+k2+d3(a1,mir(a2)) for a1,k1 in FA[m][c].items() for a2,k2 in FA[m][c].items())
    return 2+best+2**kc-1
if __name__=="__main__":
    M=int(sys.argv[1]); FA,SA,beta=build(M)
    from lib import conj
    sh=lambda a:''.join(map(str,a[::-1]))
    for m in range(1,M+1):
        print(f"m={m} beta={beta[m]} (b={conj(m)[1]})  FA sizes {[len(FA[m][c]) for c in (0,1)]} SA sizes {[len(SA[m][c]) for c in (0,1)]}", end='')
        n=m+1; da=deta(FA,n); print(f"   Det_a({n})>={da}  2b+1={2*conj(m)[1]+1} margin {da-2*conj(m)[1]-1}")
        if m>=M-1:
            for c in (0,1):
                print("   F c=",c,[(sh(a),k) for a,k in FA[m][c].items()]); print("   S c=",c,[(sh(a),k) for a,k in SA[m][c].items()])
