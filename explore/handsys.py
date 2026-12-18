# Five-sequence anchor system (U,W,Y,Z,beta) -- see proof.md Section 10.  Rigorous lower bounds:
#  for z in G_m(c,2), c != class(m):  d(0^m,z) >= min( U_m + d3(T2@1,zf), W_m + d3(T1@2,zf), Y_m + d3(T0@2,zf), Z_m + d3(T0@1,zf) ),  B_m >= beta_m.
import sys
from fractions import Fraction as Fr
INF=float('inf')
def system(M):
    # level 1: free class = {1}; gate class empty. d(0,(1@1))=1, d(0,(1@2))=1.  anchors: '@1' (U and Z coincide), '@2' (W and Y coincide)
    U={1:1}; W={1:1}; Y={1:1}; Z={1:1}; be={0:0,1:1}
    for m in range(2,M+1):
        nu=m//2; mu=(m-1)//2; x=2**(nu-1); y=2**mu
        u,w,yy,z,b=U[m-1],W[m-1],Y[m-1],Z[m-1],be[m-1]
        U[m]=1+min(u+2*x-1, w+x-1, yy+x-1, z+x)
        Y[m]=y+1+min(u+2*x-1, w+x, yy+x, z+x)
        W[m]=b+2*x
        Z[m]=b+y+2*x
        be[m]=min(y+min(u+x-1, w+2*x-1, yy+x, z+x-1), b+2*y)
    return U,W,Y,Z,be
def deta_lb(U,W,Y,Z,n):
    m=n-1; Nc=m//2; X=2**((m+1)//2-1)
    u,w,y,z=U[m],W[m],Y[m],Z[m]
    pairs=[u+z, u+y+1, 2*u+X-1, u+w+X, 2*w+1, w+y+X, w+z+X, 2*y+X, y+z+X, 2*z+X-1]
    return 1+2**Nc+min(pairs)
if __name__=="__main__":
    sys.path.insert(0,'.'); from lib import conj
    M=int(sys.argv[1]); U,W,Y,Z,be=system(M)
    for m in range(1,M+1):
        k=m//2; f=lambda v: f"{v}({v/2**k:.4f})"
        n=m+1; lb=deta_lb(U,W,Y,Z,n); bm=conj(m)[1]
        print(f"m={m} U={f(U[m])} W={f(W[m])} Y={f(Y[m])} Z={f(Z[m])} beta={f(be[m])} b={bm} | Det_a({n})>={lb} margin {lb-2*bm-1} ({(lb-2*bm-1)/2**k:.4f})")
