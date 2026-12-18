from vrelax import *
from lib import dist, enc
def show(t): return ''.join(map(str,t[::-1]))
def trace(m,po,pe,t,ind=0):
    pad='  '*ind
    if m==0: return
    s=pure(m,po,pe); p=s[-1]; q=t[-1]; t1=t[:-1]; val=V(m,po,pe,t)
    true=int(dist(m,enc(list(s)))[enc(list(t))])
    print(pad+f"V{m}({show(s)} -> {show(t)}) = {val}  true {true}")
    if val==true: return
    if p==q: return trace(m-1,po,pe,t1,ind+1)
    c=cls(m); r=3-p-q; sep=pure(m-1,1,1)
    def cross(a,b):
        if {a,b}=={0,2}: return None
        nj=a if b==1 else b
        return (c,2-nj)
    g=cross(p,q)
    if g is None:
        if V(m-1,po,pe,sep)+1+V(m-1,1,1,t1)==val:
            print(pad+" direct via sep"); trace(m-1,po,pe,sep,ind+1); trace(m-1,1,1,t1,ind+1); return
    else:
        a=Vvec(m-1,po,pe,*g); b=LBvec(m-1,g[0],g[1],t1)
        if int((a+b).min())+1==val:
            i=int((a+b).argmin()); z=gate(m-1,*g)[i]
            tz=int(dist(m-1,enc(list(z)))[enc(list(t1))])
            print(pad+f" direct via gate{g} z={show(z)}: V(s',z)={a[i]} LB(z,t')={b[i]} L={Lfun(z,t1)} true d(z,t')={tz}")
            trace(m-1,po,pe,z,ind+1); return
    print(pad+" detour (not traced)")
import sys
n=int(sys.argv[1]); which=sys.argv[2]
tg=dict(a=pure(n,2,2),b=pure(n,1,1),c=pure(n,1,2),d=pure(n,2,1))[which]
trace(n,0,0,tg)
