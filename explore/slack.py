# Test of the "anchor triangle + look-ahead" scheme:
# for the direct crossing z of disc n (objectives b,c,d and all pure pairs), is
#   max_{z* in F} [ d(s',z*) - d(z,z*) ]  + 1 +  LB_r(z,t')  >=  d_n(s,t)   for every z in the gate ?
from bnd import *
from anch import is_anchor
M=int(sys.argv[1]); RMAX=int(sys.argv[2]); lv=build(M); D=exact_metric(lv,M)
LB=[[lv[m].L for m in range(M+1)]]
for r in range(1,RMAX+1):
    cur=[np.zeros((1,1),dtype=np.int64)]
    for m in range(1,M+1):
        P=LB[r-1][m-1]; l=lv[m]
        cur.append(np.maximum(step(l,P,l.par,l.top,P,P[:,l.prev.sep],P[l.prev.sep,:]),l.L))
    LB.append(cur)
def gj(a,b):
    nj=a if b==1 else b
    return 2-nj
for q in (0,1):
  for r in (0,RMAX):
    for n in range(4,M+1):
        m=n-1; l=lv[m]; c=cls(n)
        anchors=np.array([i for i,t in enumerate(l.states) if is_anchor(t,q)])
        worst=0; cnt=0; tot=0; eg=None
        objs=[('b',pure(n,0,0),pure(n,1,1)),('c',pure(n,0,0),pure(n,1,2)),('d',pure(n,0,0),pure(n,2,1))]
        for name,s,t in objs:
            p,qq=s[-1],t[-1]
            if {p,qq}=={0,2}: continue          # crossing at sep: nothing to prove
            G=l.gidx[(c,gj(p,qq))]; si=l.idx[s[:-1]]; ti=l.idx[t[:-1]]
            Dn=int(D[n][lv[n].idx[s],lv[n].idx[t]])
            first=(D[m][si,anchors][None,:]-D[m][np.ix_(G,anchors)]).max(axis=1)    # anchor-triangle bound on d(s',z)
            second=LB[r][m][G,ti]
            sl=first+1+second-Dn; tot+=len(G); cnt+=int((sl<0).sum())
            if sl.min()<worst: worst=int(sl.min()); eg=(name,''.join(map(str,l.states[G[int(sl.argmin())]][::-1])))
        print(f"anchors F_{q}, look-ahead r={r}, n={n}: gate elements {tot}, failing {cnt}, worst slack {worst} {eg or ''}")
