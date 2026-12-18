"""Independent cross-check of the gate recursion (proof.md, Propositions 2.4-2.6) against brute-force BFS.
For every m <= MMAX (default 8) and every ordered pair (x,y) of boundary states of m discs it compares
  * the distance given by the recursion with the BFS distance, and
  * the number of geodesics given by the recursion with the BFS count of shortest paths.
This is a deliberately naive, separate implementation (pure Python, dictionaries); boundary.c is the fast one."""
import sys, itertools
from collections import deque
MMAX=int(sys.argv[1]) if len(sys.argv)>1 else 8
cls=lambda i: i%2
def phys(i,d): return 'N1' if d==0 else ('N2' if d==2 else ('O' if i%2 else 'E'))   # disc i (1-based), digit d
def neighbors(s):
    m=len(s); top={}
    for i in range(1,m+1): top.setdefault(phys(i,s[i-1]),i)
    for p,i in top.items():
        for g in range(3):
            if g==s[i-1]: continue
            q=phys(i,g)
            if q in top and top[q]<i: continue
            yield s[:i-1]+(g,)+s[i:]
def bfs(src):
    dist={src:0}; cnt={src:1}; dq=deque([src])
    while dq:
        u=dq.popleft()
        for v in neighbors(u):
            if v not in dist: dist[v]=dist[u]+1; cnt[v]=cnt[u]; dq.append(v)
            elif dist[v]==dist[u]+1: cnt[v]+=cnt[u]
    return dist,cnt
def gate(m,c,j):
    free=[i for i in range(1,m+1) if cls(i)!=c]; out=[]
    for ch in itertools.product([j,1],repeat=len(free)):
        y=[j]*m
        for i,v in zip(free,ch): y[i-1]=v
        out.append(tuple(y))
    return out
def boundary(m):
    B={tuple([1]*m)}
    for c in (0,1):
        for j in (0,2): B.update(gate(m,c,j))
    return sorted(B)
def crossing(mu,a,b):
    """set of configurations of discs 1..mu-1 in which disc mu may move between digits a and b"""
    if {a,b}=={0,2}: return [tuple([1]*(mu-1))]
    nj=a if b==1 else b
    return gate(mu-1,cls(mu),2-nj)
D={0:{((),()):(0,1)}}
for m in range(1,MMAX+1):
    P=D[m-1]; cur={}; B=boundary(m)
    for x in B:
        for y in B:
            p,q=x[-1],y[-1]; x1,y1=x[:-1],y[:-1]
            if p==q: cur[(x,y)]=P[(x1,y1)]; continue
            r=3-p-q; best=None; num=0
            def offer(val,n):
                global best,num
                if best is None or val<best: best,num=val,n
                elif val==best: num+=n
            for z in crossing(m,p,q):                                   # disc m moves once
                offer(P[(x1,z)][0]+1+P[(z,y1)][0], P[(x1,z)][1]*P[(z,y1)][1])
            for z1 in crossing(m,p,r):                                  # disc m moves twice, via the third position
                for z2 in crossing(m,r,q):
                    offer(P[(x1,z1)][0]+1+P[(z1,z2)][0]+1+P[(z2,y1)][0], P[(x1,z1)][1]*P[(z1,z2)][1]*P[(z2,y1)][1])
            cur[(x,y)]=(best,num)
    D[m]=cur
    bad=0
    for x in B:
        dist,cnt=bfs(x)
        for y in B:
            if cur[(x,y)]!=(dist[y],cnt[y]): bad+=1
    print("m=%d: |boundary|=%d, pairs %d, mismatches with BFS (distance or geodesic count): %d"%(m,len(B),len(B)**2,bad),flush=True)
