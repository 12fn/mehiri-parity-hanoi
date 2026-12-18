"""Independent check: number of shortest solutions by plain BFS path counting (small n).  usage: python3 count_bfs.py NMAX"""
import sys
from collections import deque
def solve(n):
    phys=lambda i,d: 0 if d==0 else (3 if d==2 else (1 if (i+1)%2==0 else 2))
    def nb(s):
        top={}
        for i in range(n): top.setdefault(phys(i,s[i]),i)
        for p,i in top.items():
            for g in range(3):
                if g==s[i]: continue
                q=phys(i,g)
                if q in top and top[q]<i: continue
                yield s[:i]+(g,)+s[i+1:]
    s0=(0,)*n; dist={s0:0}; cnt={s0:1}; dq=deque([s0])
    while dq:
        u=dq.popleft()
        for v in nb(u):
            if v not in dist: dist[v]=dist[u]+1; cnt[v]=cnt[u]; dq.append(v)
            elif dist[v]==dist[u]+1: cnt[v]+=cnt[u]
    T=[tuple([2]*n),tuple([1]*n),tuple(1 if (i+1)%2 else 2 for i in range(n)),tuple(2 if (i+1)%2 else 1 for i in range(n))]
    return [(dist[t],cnt[t]) for t in T]
for n in range(1,int(sys.argv[1])+1): print(n,solve(n),flush=True)
