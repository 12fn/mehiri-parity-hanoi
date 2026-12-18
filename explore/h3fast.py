# classical 3-peg Hanoi distance between arbitrary states, vectorised (largest differing disc moves once or twice)
import numpy as np
def digits(codes,k):
    codes=np.asarray(codes,dtype=np.int64); return np.stack([(codes//3**i)%3 for i in range(k)],axis=1) if k else np.zeros((len(codes),0),dtype=np.int64)
def perf(S):
    """P[n,kappa,peg] = distance from the bottom kappa discs of state n to the perfect tower on peg"""
    n,k=S.shape; P=np.zeros((n,k+1,3),dtype=np.int64)
    for kap in range(1,k+1):
        for peg in range(3):
            g=np.full(n,peg); tot=np.zeros(n,dtype=np.int64)
            for i in range(kap-1,-1,-1):
                ne=S[:,i]!=g; tot+=ne*(1<<i); g=np.where(ne,3-S[:,i]-g,g)
            P[:,kap,peg]=tot
    return P
def pair(codesA,codesB,k):
    A=digits(codesA,k); B=digits(codesB,k); PA=perf(A); PB=perf(B); n1,n2=len(A),len(B)
    out=np.zeros((n1,n2),dtype=np.int64); done=np.zeros((n1,n2),dtype=bool)
    for kap in range(k-1,-1,-1):
        i=A[:,kap][:,None]; j=B[:,kap][None,:]; diff=(i!=j)&~done
        if not diff.any(): continue
        l=3-i-j; l=np.where(i==j,0,l)
        ii=np.broadcast_to(i,(n1,n2)); jj=np.broadcast_to(j,(n1,n2)); ll=np.broadcast_to(l,(n1,n2))
        r1=np.arange(n1)[:,None]; r2=np.arange(n2)[None,:]
        o1=PA[r1,kap,ll]+1+PB[r2,kap,ll]
        o2=PA[r1,kap,jj]+1+((1<<kap)-1)+1+PB[r2,kap,ii]
        out=np.where(diff,np.minimum(o1,o2),out); done|=diff
    return out
if __name__=="__main__":
    from hanoi3 import allpairs
    for k in (1,2,3,5,6):
        D=allpairs(k); c=np.arange(3**k); assert (pair(c,c,k)==D).all()
    print("h3fast ok")
