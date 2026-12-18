# streaming version of vlook.py: V-relaxation with look-ahead r = 0..R, deficits for objectives b,c,d (and a) up to n = M
from bnd import *
import time
M=int(sys.argv[1]); R=int(sys.argv[2])
types=[(po,pe) for po in range(3) for pe in range(3)]; SEP=types.index((1,1))
prev=Level(0,None); prev.prev=None
LBprev=[prev.L]*(R+1)                     # LB_r at level m-1
V=[np.zeros((9,1),dtype=np.int64) for r in range(R+1)]
for m in range(1,M+1):
    t0=time.time(); l=Level(m,prev); l.prev=prev
    rows_top=[pure(m,po,pe)[-1] for (po,pe) in types]; out=[]
    for r in range(R+1):
        V[r]=step(l,V[r],np.arange(9),rows_top,LBprev[r],V[r][:,prev.sep],V[r][SEP,:])
        v=tuple(int(V[r][0,l.idx[t]]) for t in (pure(m,2,2),pure(m,1,1),pure(m,1,2),pure(m,2,1)))
        out.append(tuple(a-b for a,b in zip(conj(m),v)))
    print(f"n={m}: deficits (a,b,c,d) for r=0..{R}: {out}   [{time.time()-t0:.0f}s]",flush=True)
    if m<M:
        new=[l.L]
        for r in range(1,R+1):
            P=LBprev[r-1]
            new.append(np.maximum(step(l,P,l.par,l.top,P,P[:,prev.sep],P[prev.sep,:]),l.L))
        LBprev=new
    prev=l
