"""Exploration: list the gate states w != z* where F_m(w)+d(w,sep)+1-b_n <= 1 (objective (b)), with true values."""
import sys, os
HERE=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(HERE,'..','..')
for d in ('gate3','explore','scripts'): sys.path.insert(0,os.path.join(R,d))
import gen, bnd
from candidates import abcd
M=int(sys.argv[1]); T=int(sys.argv[2]) if len(sys.argv)>2 else 1
lv=bnd.build(M); D=bnd.exact_metric(lv,M)
cur=gen.base()
for m in range(1,M+1):
    cur=gen.step(m,cur,gen.NumB(m)); F,SI,SII,beta,ob=cur
    n=m+1; l=lv[m]; s0=l.idx[bnd.pure(m,0,0)]; sp=l.sep; c=n%2; fc=m%2; G=l.gidx[(c,2)]
    b_=abcd(n)[1]
    if m<7: continue
    for zi in G:
        z=l.states[zi]; d1=int(D[m][s0,zi]); d2=int(D[m][zi,sp]); f=gen.evalprof(F,m,fc,z); s=gen.evalprof(SI,m,fc,z)
        if f+d2+1-b_<=T: print(f"n={n} w={''.join(map(str,z[::-1]))} d1={d1} F={f} d2={d2} SI={s} true_excess={d1+d2+1-b_} F_excess={f+d2+1-b_}")
