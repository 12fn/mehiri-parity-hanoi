#!/usr/bin/env python3
"""Referee checks. Re-implements (10.3), (10.4), three-peg BFS, and the symbolic steps of Theorems H, I from the TEXT.
Imports only scripts/candidates.py. Reads bfs_out.txt produced by ref_bfs (own BFS)."""
import sys, re, collections, itertools
from fractions import Fraction as F
sys.path.insert(0, '../scripts')
from candidates import abcd

def system(M):
    U={1:1};W={1:1};Y={1:1};Z={1:1};B={0:0,1:1}
    for m in range(2,M+1):
        x=2**(m//2-1); y=2**((m-1)//2)
        u,w,yy,z,b=U[m-1],W[m-1],Y[m-1],Z[m-1],B[m-1]
        U[m]=1+min(u+2*x-1,w+x-1,yy+x-1,z+x)
        Y[m]=y+1+min(u+2*x-1,w+x,yy+x,z+x)
        W[m]=b+2*x
        Z[m]=b+y+2*x
        B[m]=min(y+min(u+x-1,w+2*x-1,yy+x,z+x-1),b+2*y)
    return U,W,Y,Z,B
U,W,Y,Z,BE=system(400)

def f104(n):
    m=n-1; X=2**(-(-m//2)-1); u,w,y,z=U[m],W[m],Y[m],Z[m]
    return 1+2**(m//2)+min(u+z,u+y+1,2*u+X-1,u+w+X,2*w+1,w+y+X,w+z+X,2*y+X,y+z+X,2*z+X-1)

# three-peg BFS (classical), config = tuple, index 0 = smallest disc
def bfs3(src):
    d={src:0}; dq=collections.deque([src])
    while dq:
        s=dq.popleft()
        for i,p in enumerate(s):
            if p in s[:i]: continue
            for q in range(3):
                if q!=p and q not in s[:i]:
                    t=s[:i]+(q,)+s[i+1:]
                    if t not in d: d[t]=d[s]+1; dq.append(t)
    return d
def anc(f,j,q): return (j,)*(f-1)+(q,)

bad=0
# --- 10.1 three-peg facts for f<=9
for f in range(1,10):
    X=2**(f-1); T=lambda j:(j,)*f
    D={k:bfs3(v) for k,v in {'U':anc(f,2,1),'W':anc(f,1,2),'Y':anc(f,0,2),'Z':anc(f,0,1)}.items()}
    exp2={'U':(2*X-1,'>='),'W':(X-1,'=='),'Y':(X-1,'=='),'Z':(X,'>=')}
    exp1={'U':(X-1,'=='),'Z':(X-1,'=='),'W':(2*X-1,'>='),'Y':(X,'>=')}
    for k in D:
        for T_,e in ((T(2),exp2),(T(1),exp1)):
            v,op=e[k]; a=D[k][T_]
            if not (a==v if op=='==' else a>=v): bad+=1; print("FAIL d3",f,k,T_,a,v)
            if op=='>=' and a!=v: print("note: d3 bound not tight",f,k,a,v)
    d2=bfs3(T(2)); mn=min(d2[w] for w in itertools.product((0,1),repeat=f))
    if mn<X: bad+=1; print("FAIL F4",f,mn)
    mir=lambda a:tuple(2-v for v in a)
    A={'U':anc(f,2,1),'W':anc(f,1,2),'Y':anc(f,0,2),'Z':anc(f,0,1)}
    lb={('U','Z'):0,('U','Y'):1,('U','U'):X-1,('U','W'):X,('W','W'):1,('W','Y'):X,('W','Z'):X,('Y','Y'):X,('Y','Z'):X,('Z','Z'):X-1}
    eq={('U','Z'),('U','U'),('Z','Z')}
    for (a,b),v in lb.items():
        t=D[a][mir(A[b])]; t2=D[b][mir(A[a])]
        if t!=t2: bad+=1; print("FAIL symmetry",f,a,b)
        if t<v or ((a,b) in eq and t!=v): bad+=1; print("FAIL pair",f,a,b,t,v)
print("10.1: F-facts, listed d3 values, F4 and the ten pair bounds of Prop 10.2 hold by own 3-peg BFS, f<=9")

# --- parse BFS
OPT={};TT=collections.defaultdict(list);DD={}
for line in open('bfs_out.txt'):
    m=re.match(r'OPT n=(\d+) a=(\d+) b=(\d+) c=(\d+) d=(\d+)',line)
    if m: g=list(map(int,m.groups())); OPT[g[0]]=g[1:]
    m=re.match(r'T n=(\d+) zphi=(\d+) d=(\d+)',line)
    if m: TT[int(m.group(1))].append((tuple(int(ch) for ch in m.group(2)),int(m.group(3))))
    m=re.match(r'DD n=(\d+) (\w) dir=(\d+) det=(\d+) zero=(\d+)',line)
    if m: DD[(int(m.group(1)),m.group(2))]=(int(m.group(3)),int(m.group(4)),int(m.group(5)))
NMAX=max(OPT); print("BFS data for n = 1 ..",NMAX)
OPT[0]=[0,0,0,0]
# optimum vs candidates
for n in range(1,NMAX+1):
    if tuple(OPT[n])!=abcd(n): bad+=1; print("optimum != candidate",n,OPT[n],abcd(n))
# --- (i) Prop 10.1
for m in range(1,NMAX+1):
    f=(m+1)//2
    assert len(TT[m])==2**f
    D={k:bfs3(v) for k,v in {'U':anc(f,2,1),'W':anc(f,1,2),'Y':anc(f,0,2),'Z':anc(f,0,1)}.items()}
    K={'U':U[m],'W':W[m],'Y':Y[m],'Z':Z[m]}
    sl=[]
    for z,d in TT[m]:
        psi=min(K[k]+D[k][z] for k in K)
        sl.append(d-psi)
        if d<psi: bad+=1; print("FAIL Prop10.1",m,z,d,psi)
    Bm=OPT[m][1]
    if Bm<BE[m]: bad+=1; print("FAIL B>=beta",m,Bm,BE[m])
    print(f"  m={m:2d} |T_m|={2**f:4d} min slack d-Psi={min(sl)} max={max(sl)} #equal={sl.count(0)}  B_m={Bm} beta_m={BE[m]} b_m={abcd(m)[1]}")
# --- (ii) Dir/Det
for n in range(1,NMAX+1):
    k=n//2; row=[]
    for o,i in zip('abcd',range(4)):
        di,de,ze=DD[(n,o)]
        assert ze==65535          # target never reachable without moving disc n
        if not di<de: bad+=1; print("FAIL Dir<Det",n,o,di,de)
        if min(di,de)!=OPT[n][i]: bad+=1; print("FAIL min(Dir,Det)!=opt",n,o)
        row.append(f"{o}:{di},{de}")
    Bp=OPT[n-1][1]; be=BE[n-1]
    if n>=2:
        lb=f104(n); de=DD[(n,'a')][1]
        if lb>de: bad+=1; print("FAIL (10.4)<=Det_a",n,lb,de)
        if not lb>2*abcd(n-1)[1]+1: bad+=1; print("FAIL (10.4)>2b+1",n)
        row.append(f"(10.4)={lb} margin_vs_2b+1={lb-2*abcd(n-1)[1]-1}")
    if DD[(n,'a')][0]!=2*Bp+1: bad+=1; print("FAIL Dir_a",n)
    # Theorem G.3 exact and Theorem I bounds
    detb=DD[(n,'b')][1]
    if detb!=Bp+2**((n-1)//2+1): bad+=1; print("FAIL G.3",n,detb)
    lbb=be+2**((n-1)//2+1)
    if lbb>detb: bad+=1; print("FAIL lb_b<=Det_b",n)
    if n>=2 and not lbb>abcd(n)[1]: bad+=1; print("FAIL lb_b>b_n",n)
    if n%2==1:
        lbc=be+3*2**k-1; detc=DD[(n,'c')][1]
        if lbc>detc: bad+=1; print("FAIL lb_c<=Det_c",n,lbc,detc)
        if n>=2 and not lbc>abcd(n)[2]: bad+=1; print("FAIL lb_c>c_n",n)
        row.append(f"lb_c={lbc}")
        # G.2
        if DD[(n,'d')][0]!=Bp+2**((n-1)//2): bad+=1; print("FAIL G.2",n)
    else:
        lbd=be+2**(k+1)-1; detd=DD[(n,'d')][1]
        if lbd>detd: bad+=1; print("FAIL lb_d<=Det_d",n,lbd,detd)
        if not lbd>abcd(n)[3]: bad+=1; print("FAIL lb_d>d_n",n)
        row.append(f"lb_d={lbd}")
        if DD[(n,'c')][0]!=Bp+2**((n-2)//2): bad+=1; print("FAIL G.1",n)
    row.append(f"lb_b={lbb}")
    print(f"  n={n:2d} (Dir,Det) "+"  ".join(row))

# --- text claims on beta
print("beta==b for m<=9:",all(BE[m]==abcd(m)[1] for m in range(0,10)),"; beta_10,b_10 =",BE[10],abcd(10)[1],
      "; beta<b for 10<=m<=400:",all(BE[m]<abcd(m)[1] for m in range(10,401)))
print("beta<=b for all m<=400:",all(BE[m]<=abcd(m)[1] for m in range(0,401)))
for m in (300,301): print(" ratios m=%d:"%m,{k:float(F(s[m],2**(m//2))) for k,s in zip('UWYZb',(U,W,Y,Z,BE))})
# Lemma 7.1
for k in range(0,190):
    assert abcd(2*k)[1]<=F(19,7)*2**k and abcd(2*k+1)[1]<=F(27,7)*2**k
    assert abcd(2*k)[1]<=3*2**k-3 or k==0 and abcd(0)[1]==0
    assert abcd(2*k+1)[1]<=2**(k+2)-3
    if k>=2: assert abcd(2*k)[1]==abcd(2*k-3)[1]+7*2**(k-2)-1
    if k>=1: assert abcd(2*k+1)[1]==abcd(2*k-2)[1]+5*2**(k-1)-1
print("Lemma 7.1 bounds and (8.1)-type identities numerically ok to index 380")
# margins of Theorem H (iv)
mg=[f104(n)-2*abcd(n-1)[1]-1 for n in range(2,22)]
print("margins n=2..21:",mg, mg==[1,2,3,3,5,7,7,13,13,25,23,49,43,97,83,191,163,381,321,759])
print("min margin (10.4)-(2b+1) over 2<=n<=400:",min(f104(n)-2*abcd(n-1)[1]-1 for n in range(2,401)))

# --- Theorem H (i)-(iii): own symbolic re-derivation. theta~_m = at[s][m%2]*K, K=2^floor(m/2)
star={'U':(F(7,3),F(10,3)),'W':(F(35,12),F(11,3)),'Y':(F(17,6),F(13,3)),'Z':(F(41,12),F(14,3)),'b':(F(8,3),F(23,6))}
at={s:(v[0]*F(99,100),v[1]*F(99,100)) for s,v in star.items()}
seqs={'U':U,'W':W,'Y':Y,'Z':Z,'b':BE}
for s in at:
    if not at[s][0]*2**10<=seqs[s][20]: bad+=1; print("FAIL base",s)
    print(f"  base m=20 {s}: tilde={float(at[s][0]*1024):.2f} exact={seqs[s][20]}")
for par in (0,1):
    # express everything as polynomial a*K+c with K=2^floor(m/2)
    if par==0: x=F(1,2); y=F(1,2); sc=F(1,2); kmin=11
    else: x=F(1,2); y=F(1); sc=F(1); kmin=10
    p={s:at[s][1-par]*sc for s in at}
    lin=lambda a,c:(a,c)
    rhs={'U':[(p['U']+2*x,1-1),(p['W']+x,1-1),(p['Y']+x,1-1),(p['Z']+x,1)],
         'Y':[(y+p['U']+2*x,1-1),(y+p['W']+x,1),(y+p['Y']+x,1),(y+p['Z']+x,1)],
         'W':[(p['b']+2*x,0)],'Z':[(p['b']+y+2*x,0)],
         'b':[(y+p['U']+x,-1),(y+p['W']+2*x,-1),(y+p['Y']+x,0),(y+p['Z']+x,-1),(p['b']+2*y,0)]}
    cnt=0; worst=None
    for s,l in rhs.items():
        for a,c in l:
            cnt+=1; dA=a-at[s][par]
            if not(dA>=0 and dA*2**kmin+c>=0): bad+=1; print("FAIL sub-solution",par,s,a,c)
            if worst is None or dA<worst[0]: worst=(dA,s,c)
    X=F(1,2) if par==0 else F(1)
    a_=at; g=lambda s:a_[s][par]
    pl=[(g('U')+g('Z'),0),(g('U')+g('Y'),1),(2*g('U')+X,-1),(g('U')+g('W')+X,0),(2*g('W'),1),(g('W')+g('Y')+X,0),(g('W')+g('Z')+X,0),(2*g('Y')+X,0),(g('Y')+g('Z')+X,0),(2*g('Z')+X,-1)]
    bub=(F(19,7),F(27,7))[par]
    mA=min(1+A-2*bub for A,C in pl)
    for A,C in pl:
        # need 1+K+A*K+C > 2*bub*K+1 for all K=2^k, k>=10
        dA=1+A-2*bub
        if not (dA>0 and dA*2**10+C>0): bad+=1; print("FAIL final",par,A,C)
    print(f"  parity {par}: {cnt} sub-solution inequalities ok for k>={kmin}; smallest slope slack {float(worst[0]):.5f} ({worst[1]}, C={worst[2]}); final min slope {float(mA):.4f}")
# is alpha* an exact fixed point (slack 0 at eps=0)?
for par in (0,1):
    if par==0: x=F(1,2); y=F(1,2); sc=F(1,2)
    else: x=F(1,2); y=F(1); sc=F(1)
    p={s:star[s][1-par]*sc for s in star}
    fp={'U':min(p['U']+2*x,p['W']+x,p['Y']+x,p['Z']+x),'Y':y+min(p['U']+2*x,p['W']+x,p['Y']+x,p['Z']+x),'W':p['b']+2*x,'Z':p['b']+y+2*x,
        'b':min(y+min(p['U']+x,p['W']+2*x,p['Y']+x,p['Z']+x),p['b']+2*y)}
    print("  alpha* fixed point parity",par,{s:(str(fp[s]),str(star[s][par])) for s in fp})
# Theorem I symbolic
ab_e,ab_o=at['b']
print("Theorem I slopes:",[float(v) for v in (ab_o/2+1-F(19,7), ab_e+2-F(27,7), ab_e+3-(F(27,14)+F(5,2)), ab_o/2+2-(F(19,14)+F(3,2)))])
for n in range(2,401):
    k=n//2; be=BE[n-1]
    assert be+2**((n-1)//2+1)>abcd(n)[1]
    if n%2: assert be+3*2**k-1>abcd(n)[2]
    else: assert be+2**(k+1)-1>abcd(n)[3]
    if n>=3 and n%2: assert abcd(n)[2]==abcd(n-2)[1]+5*2**(k-1)-1
    if n%2==0: assert abcd(n)[3]==abcd(n-2)[1]+3*2**(k-1)-1
for m in range(20,401):
    for s in at: assert at[s][m%2]*2**(m//2)<=seqs[s][m],(s,m)
print("Theorem I direct inequalities n<=400 ok; sub-solution <= exact for 20<=m<=400")
print("TOTAL FAILURES:",bad)
