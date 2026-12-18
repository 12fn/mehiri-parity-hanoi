# Test: for pure(-ish) s in ∂ and w in gate G, is there an anchor a in G∩F_r on a geodesic from s to w?
from bnd import *
from anch import is_anchor
M=int(sys.argv[1]); lv=build(M); D=exact_metric(lv,M)
for q in (0,1):
  for r in (0,1,2):
    for m in range(4,M+1):
        l=lv[m]; S=[i for i,t in enumerate(l.states) if is_anchor(t,q)]
        tot=bad=0; mx=0; eg=None
        for (c,j),G in l.gidx.items():
            An=np.array([i for i in G if is_anchor(l.states[i],r)])
            best=minplus(D[m][np.ix_(S,An)],D[m][np.ix_(An,G)]); true=D[m][np.ix_(S,G)]
            tot+=true.size; b=(best>true); bad+=int(b.sum())
            if b.any() and int((best-true).max())>mx:
                mx=int((best-true).max()); i,k=np.unravel_index(np.argmax(best-true),b.shape)
                eg=''.join(map(str,l.states[S[i]][::-1]))+'->'+''.join(map(str,l.states[G[k]][::-1]))+f' gate{(c,j)}'
        print(f"sources F_{q} anchors F_{r} m={m}: pairs {tot} failing {bad} maxexcess {mx} {eg or ''}")
