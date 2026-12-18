from lib import *
import sys
n=int(sys.argv[1]); obj=sys.argv[2]
T=dict(zip('abcd',targets(n)))[obj]
D0=dist(n,0); DT=dist(n,T); L=int(D0[T])
def nb(v):
    s=dec(v,n); phys=lambda i,d: 'N1' if d==0 else ('N2' if d==2 else ('E' if (i+1)%2==0 else 'O'))
    top={}
    for i in range(n):
        p=phys(i,s[i]); top.setdefault(p,i)
    out=[]
    for p,i in top.items():
        for g in range(3):
            if g==s[i]: continue
            q=phys(i,g)
            if q in top and top[q]<i: continue
            out.append((v+(g-s[i])*3**i,i+1,p,q))
    return out
v=0; path=[]
while v!=T:
    c=[x for x in nb(v) if D0[x[0]]==D0[v]+1 and D0[x[0]]+DT[x[0]]==L]
    w=c[0]; path.append((w[1],w[2],w[3],len(c))); v=w[0]
cnt={}
for d,p,q,c in path: cnt[d]=cnt.get(d,0)+1
print(L,' '.join(f"{d}:{p}>{q}"+('*' if c>1 else '') for d,p,q,c in path))
print('moves per disc',sorted(cnt.items()))
