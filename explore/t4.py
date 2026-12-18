from lib import *; from hanoi3 import *
import itertools,sys
m=int(sys.argv[1]); rmax=int(sys.argv[2])
def pure(m,pa,pb): # class of disc i (1-based): odd->pa... use odd/even explicit
    return [pa if (i+1)%2 else pb for i in range(m)]
def gates(m):
    out=[]
    for fixedpar in (0,1):      # parity (i+1)%2 == fixedpar is the tower class
        for j in (0,2):
            free=[i for i in range(m) if (i+1)%2!=fixedpar]
            for ch in itertools.product([j,1],repeat=len(free)):
                y=[j]*m
                for i,c in zip(free,ch): y[i]=c
                out.append(((fixedpar,j),y))
    return out
def family(m,r):
    out=[]
    for pa in range(3):
        for pb in range(3):
            base=pure(m,pa,pb)
            for tops in itertools.product(range(3),repeat=min(r,m)):
                w=list(base); 
                for t,c in enumerate(tops): w[m-1-t]=c
                out.append(w)
    return out
G=gates(m)
for (pa,pb) in [(0,0),(1,1),(0,1),(1,0),(0,2),(1,2),(2,1)]:
    s=pure(m,pa,pb); D=dist(m,enc(s))
    res=[]
    for r in range(rmax+1):
        F=family(m,r); bad=0; mx=0; eg=None
        for (g,y) in G:
            best=min(int(D[enc(w)])+L(w,y) for w in F); dy=int(D[enc(y)])

            if best>dy:
                bad+=1
                if best-dy>mx: mx=best-dy; eg=(g,''.join(map(str,y[::-1])))
        res.append((r,bad,mx,eg))
    print('m',m,'source odd@%d even@%d'%(pa,pb),'gate elems',len(G),res)
