"""Exploration: objectives (c) (n odd), (d) (n even) and (b): min over w != optimal crossing of F_m(w) + LB_r(w,t') + 1 - opt, r = 0 (class projection), 3."""
import sys, os
HERE=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(HERE,'..','..')
for d in ('gate3','explore','scripts'): sys.path.insert(0,os.path.join(R,d))
import gen, bnd
from candidates import abcd
M=int(sys.argv[1])
lv=bnd.build(M); D=bnd.exact_metric(lv,M)
LB=[lv[0].L]*4
cur=gen.base()
for m in range(1,M+1):
    l=lv[m]; new=[l.L]
    for r in range(1,4):
        P=LB[r-1]; new.append(bnd.step(l,P,l.par,l.top,P,P[:,l.prev.sep],P[l.prev.sep,:]))
    LB=new
    cur=gen.step(m,cur,gen.NumB(m)); F,SI,SII,beta,ob=cur
    n=m+1; s0=l.idx[bnd.pure(m,0,0)]; sp=l.sep; c=n%2; fc=m%2; G=l.gidx[(c,2)]
    a_,b_,c_,d_=abcd(n)
    objs=[('b',sp,b_)]
    if n%2==1: objs.append(('c',l.idx[bnd.pure(m,1,2)],c_))
    else: objs.append(('d',l.idx[bnd.pure(m,2,1)],d_))
    if m<5: continue
    for nm,ti,opt in objs:
        best={}; 
        for zi in G:
            z=l.states[zi]; d1=int(D[m][s0,zi]); d2=int(D[m][zi,ti]); f=gen.evalprof(F,m,fc,z)
            if d1+d2+1==opt: continue
            for key,v in (('true',d1+d2+1-opt),('F+exact',f+d2+1-opt),('F+LB3',f+int(LB[3][zi,ti])+1-opt),('F+L',f+int(LB[0][zi,ti])+1-opt),('exact+L',d1+int(LB[0][zi,ti])+1-opt),('exact+LB3',d1+int(LB[3][zi,ti])+1-opt)):
                if key not in best or v<best[key][0]: best[key]=(v,''.join(map(str,z[::-1])))
        print(f"n={n} {nm}:",' '.join(f"{k}={v[0]}" for k,v in best.items()),'| argmin F+LB3:',best['F+LB3'][1],flush=True)
