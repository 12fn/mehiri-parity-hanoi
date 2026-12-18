from lib import *
import itertools,sys
m=int(sys.argv[1]); c=int(sys.argv[2])   # c: class (parity i%2) of moving disc m+1 -> must equal (m+1)%2
src=sys.argv[3]; dst=sys.argv[4]         # 'R0' or 'R2' for x and y families ; gate peg j
j=int(sys.argv[5])
def R(m,j): return [list(t) for t in itertools.product([j,1],repeat=m)]
free=[i for i in range(1,m+1) if i%2!=c]
gate=[]
for ch in itertools.product([j,1],repeat=len(free)):
    y=[j]*m
    for i,v in zip(free,ch): y[i-1]=v
    gate.append(y)
Dw=[dist(m,enc(w)) for w in gate]
X=R(m,int(src[1])); Y=R(m,int(dst[1]))
# all rules: per (x_e,y_e) -> choice in {j,1}
import collections
rules=list(itertools.product([j,1],repeat=4))
ok={r:0 for r in rules}; tot=0; multi=collections.Counter()
xs=sorted(set([int(src[1]),1])); ys=sorted(set([int(dst[1]),1]))
key=lambda a,b: xs.index(a)*2+ys.index(b)
for x in X:
    ex=enc(x)
    for y in Y:
        ey=enc(y); vals=[int(D[ex])+int(D[ey]) for D in Dw]; mn=min(vals); W=[tuple(gate[i][e-1] for e in free) for i,v in enumerate(vals) if v==mn]
        tot+=1; multi[len(W)]+=1
        for r in rules:
            w=tuple(r[key(x[e-1],y[e-1])] for e in free)
            if w in W: ok[r]+=1
print('pairs',tot,'opt-set sizes',dict(multi))
for r in rules: print('rule (x,y)->w for',[(a,b) for a in xs for b in ys],r,'ok',ok[r])
