# Lower bound for Det_a(n) from the class-projection relaxation (r=0):  2 + min_{z1,z2} V(0,z1) + L(z1,z2) + V(2^m,z2)
from bnd import *
M=int(sys.argv[1]); lv=build(M)
types=[(po,pe) for po in range(3) for pe in range(3)]; SEP=types.index((1,1)); T0=types.index((0,0)); T2=types.index((2,2))
V=np.zeros((9,1),dtype=np.int64)
for m in range(1,M+1):
    l=lv[m]; rows_top=[pure(m,po,pe)[-1] for (po,pe) in types]
    V=step(l,V,np.arange(9),rows_top,l.prev.L,V[:,l.prev.sep],V[SEP,:])
    n=m+1; c=cls(n); G2=l.gidx[(c,2)]; G0=l.gidx[(c,0)]
    lb=2+int((V[T0,G2][:,None]+l.L[np.ix_(G2,G0)]+V[T2,G0][None,:]).min())
    from lib import conj
    print(f"n={n}: relaxed lower bound for Det_a = {lb}   Dir_a upper bound 2b_(n-1)+1 = {2*conj(n-1)[1]+1}   margin {lb-(2*conj(n-1)[1]+1)}")
