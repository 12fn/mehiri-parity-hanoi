# Numerical validation (not part of the proof) of the five-sequence anchor bound of proof.md Section 10 against the exact metric.
from bnd import *
from handsys import system
from h3fast import pair
def c3(t): return sum(d*3**i for i,d in enumerate(t))
def d3(a,b): return int(pair([c3(a)],[c3(b)],len(a))[0,0]) if len(a) else 0
M=int(sys.argv[1]); lv=build(M); D=exact_metric(lv,M); U,W,Y,Z,be=system(M)
for m in range(1,M+1):
    l=lv[m]; s0=l.idx[pure(m,0,0)]; c=1-m%2
    assert be[m]<=D[m][s0,l.sep], m
    free=[i for i in range(1,m+1) if i%2!=c]; f=len(free); worst=10**9; tight=0
    anch=[((2,)*(f-1)+(1,),U[m]),((1,)*(f-1)+(2,),W[m]),((0,)*(f-1)+(2,),Y[m]),((0,)*(f-1)+(1,),Z[m])]
    for zi in l.gidx[(c,2)]:
        z=l.states[zi]; zf=tuple(z[i-1] for i in free)
        lb=min(k+d3(a,zf) for a,k in anch); tr=int(D[m][s0,zi]); assert lb<=tr,(m,z,lb,tr)
        worst=min(worst,tr-lb); tight+=(tr==lb)
    print(f"m={m}: beta={be[m]} <= B={int(D[m][s0,l.sep])}; type-I gate: bound <= exact on all {len(l.gidx[(c,2)])} states, min slack {worst}, tight at {tight}")
# term-level validation of the proof of Proposition 10.1: each of the four case bounds against the exact Dir / Det
for m in range(2,M+1):
    l=lv[m]; P=D[m-1]; s0=l.idx[pure(m,0,0)]
    res,direct,detour=step(l,P,l.par,l.top,P,P[:,l.prev.sep],P[l.prev.sep,:],want_detail=True)
    c=1-m%2; free=[i for i in range(1,m+1) if i%2!=c]; f=len(free)
    A=lambda j,q:(j,)*(f-1)+(q,)
    for zi in l.gidx[(c,2)]:
        z=l.states[zi]; zf=tuple(z[i-1] for i in free); q=z[-1]
        if q==2:
            assert W[m]+d3(A(1,2),zf)<=direct[s0,zi] and Y[m]+d3(A(0,2),zf)<=detour[s0,zi],(m,z)
        else:
            assert U[m]+d3(A(2,1),zf)<=direct[s0,zi] and Z[m]+d3(A(0,1),zf)<=detour[s0,zi],(m,z)
print("term-level: the four case bounds of Proposition 10.1 are <= the exact Dir / Det for all z in T_m, m <=",M)
