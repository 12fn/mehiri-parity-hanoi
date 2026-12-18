from bnd import *
M=int(sys.argv[1]); lv=build(M); D=exact_metric(lv,M)
show=lambda t:''.join(map(str,t[::-1]))
for m in range(1,M+1):
    l=lv[m]; s0=l.idx[pure(m,0,0)]; ss=l.idx[pure(m,1,1)]
    for c in (0,1):
        G=l.gidx[(c,2)]; v=D[m][s0,G]; w=D[m][ss,G]
        print(f"m={m} c={c} type {'II' if c==m%2 else 'I'} min from0={v.min()} minfromsep={w.min()}  b_m={conj(m)[1]} a={conj(m)[0]} c={conj(m)[2]} d={conj(m)[3]}")
        if m==M or m==M-1:
            for i in np.argsort(v): print("   ",show(l.states[G[i]]),int(v[i]),int(w[i]))
