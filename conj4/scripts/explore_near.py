"""Exploration: for the gate T_m = G_m(c,2) (c = class of m+1), which w have d(0^m,w) < d(0^m,t_m), t_m = free class all on 1?
Prints, by the pattern of the top free digits, the minimum of d(0,w)-d(0,t_m)."""
import sys, os, collections
HERE=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(HERE,'..','..')
for d in ('gate3','explore','scripts'): sys.path.insert(0,os.path.join(R,d))
import bnd
M=int(sys.argv[1]); K=int(sys.argv[2])
lv=bnd.build(M); D=bnd.exact_metric(lv,M)
for m in range(6,M+1):
    l=lv[m]; s0=l.idx[bnd.pure(m,0,0)]; c=(m+1)%2; G=l.gidx[(c,2)]
    t=l.idx[tuple(2 if i%2==c else 1 for i in range(1,m+1))]; dt=int(D[m][s0,t])
    free=[i for i in range(m,0,-1) if i%2!=c]
    mn=collections.defaultdict(lambda:10**9); arg={}
    for zi in G:
        if zi==t: continue
        z=l.states[zi]; key=''.join(str(z[i-1]) for i in free[:K]); v=int(D[m][s0,zi])-dt
        if v<mn[key]: mn[key]=v; arg[key]=''.join(str(z[i-1]) for i in free)
    print(f"m={m} d(0,t)={dt}:",' '.join(f"{k}:{mn[k]}" for k in sorted(mn)),flush=True)
