from lib import *
import itertools,sys
m=int(sys.argv[1]); q=int(sys.argv[2]); r=int(sys.argv[3])
def pure(m,po,pe): return [po if i%2 else pe for i in range(1,m+1)]
def fam(m,r):
    out=set()
    for po in range(3):
        for pe in range(3):
            b=pure(m,po,pe)
            for tops in itertools.product(range(3),repeat=min(r,m)):
                w=list(b)
                for k,c in enumerate(tops): w[m-1-k]=c
                out.add(tuple(w))
    return out
def gate(m,c,j):
    free=[i for i in range(1,m+1) if i%2!=c]; out=[]
    for ch in itertools.product([j,1],repeat=len(free)):
        y=[j]*m
        for i,v in zip(free,ch): y[i-1]=v
        out.append(tuple(y))
    return out
Fq=fam(m,q); Fr=fam(m,r)
for c in (0,1):
    j=2
    G=gate(m,c,j); W=[w for w in G if w in Fr]
    DW={w:dist(m,enc(list(w))) for w in W}
    bad=0; tot=0; mx=0; eg=None
    for z in G:
        Dz=dist(m,enc(list(z)))
        for t in Fq:
            et=enc(list(t)); best=min(int(Dz[enc(list(w))])+int(DW[w][et]) for w in W); d=int(Dz[et]); tot+=1
            if best>d:
                bad+=1
                if best-d>mx: mx=best-d; eg=(''.join(map(str,z[::-1])),''.join(map(str,t[::-1])))
    print(f"m={m} gate(class {c}, N{j}) |G|={len(G)} anchors in gate {len(W)} targets F_{q}: pairs {tot} failing {bad} maxexcess {mx} eg {eg}")
