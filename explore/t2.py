from lib import *
import itertools,sys
m=int(sys.argv[1])
D0=dist(m,0); Ds=dist(m,enc([1]*m)); D2=dist(m,enc([2]*m))
free=[i for i in range(m) if (m-1-i)%2==0]   # indices (0-based) with same parity as disc m
rows=[]
for ch in itertools.product([1,2],repeat=len(free)):
    y=[2]*m
    for i,c in zip(free,ch): y[i]=c
    v=enc(y); rows.append(("".join('P' if c==1 else 'N' for c in ch), int(D0[v]),int(Ds[v]),int(D2[v])))
print("free discs (small->large) pattern, d(start,y), d(y,sep), d(y, all N2)")
for r in sorted(rows,key=lambda r:r[0][::-1]): print(r, r[1]+r[2])
