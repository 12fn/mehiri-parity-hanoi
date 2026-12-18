"""Exploration (not part of any proof): are the gate3 lower-bound profiles strict away from the optimal crossing?
For n = m+1 and every w in the gate T_m = G_m(class of n, 2):
   true excess   = d(0,w) + d(w,t') + 1 - opt
   relaxed (F)   = F_m(w) + d(w,t') + 1 - opt          (gate3 first-leg profile, exact second leg)
   relaxed (F,SI)= F_m(w) + SI_m(w) + 1 - opt          (objective (b) only)
prints the minimum of each over w != optimal crossing."""
import sys, os
HERE=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(HERE,'..','..')
for d in ('gate3','explore','scripts'): sys.path.insert(0,os.path.join(R,d))
import gen, bnd
from candidates import abcd
M=int(sys.argv[1])
lv=bnd.build(M); D=bnd.exact_metric(lv,M)
cur=gen.base()
for m in range(1,M+1):
    cur=gen.step(m,cur,gen.NumB(m)); F,SI,SII,beta,ob=cur
    n=m+1; l=lv[m]; s0=l.idx[bnd.pure(m,0,0)]; sp=l.sep; c=n%2; fc=m%2; G=l.gidx[(c,2)]
    a_,b_,c_,d_=abcd(n)
    objs=[('b',sp,b_)]
    if n%2==1: objs.append(('c',l.idx[bnd.pure(m,1,2)],c_))
    else: objs.append(('d',l.idx[bnd.pure(m,2,1)],d_))
    for nm,ti,opt in objs:
        best=[10**9]*3; zs=None; nopt=0
        vals=[]
        for zi in G:
            z=l.states[zi]; d1=int(D[m][s0,zi]); d2=int(D[m][zi,ti]); f=gen.evalprof(F,m,fc,z)
            e=d1+d2+1-opt; ef=f+d2+1-opt; es=f+gen.evalprof(SI,m,fc,z)+1-opt if nm=='b' else None
            vals.append((e,ef,es,z))
            if e==0: nopt+=1; zs=z
        for e,ef,es,z in vals:
            if e==0: continue
            best[0]=min(best[0],e); best[1]=min(best[1],ef)
            if es is not None: best[2]=min(best[2],es)
        print(f"n={n} {nm}: optimal crossings {nopt}; min over other w: true excess {best[0]}, F+exact {best[1]}, F+SI {best[2] if nm=='b' else '-'}",flush=True)
