from lib import *
import itertools,sys
m=int(sys.argv[1])
D0=dist(m,0); Ds=dist(m,enc([1]*m)); D2=dist(m,enc([2]*m))
print("y (top disc first; 2=N2,1=P): d(0,y) d(sep,y) d(2^m,y)")
for t in itertools.product([2,1],repeat=m):
    y=list(t)[::-1]; v=enc(y); print(''.join(map(str,t)),int(D0[v]),int(Ds[v]),int(D2[v]))
