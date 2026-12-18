"""Upper bounds: simulates Algorithms 1-4 of Mehiri (arXiv:2510.22361v2, Section 3) move by move, checks that every move is
legal (Hanoi rule + parity rule), that the final state is the required one, and that the length is a_n, b_n, c_n, d_n.
usage: python3 upper_bound_sim.py NMAX   (default 22)"""
import sys, functools
from candidates import abcd
sys.setrecursionlimit(100000)
def H3(T,X,Y,Z):
    """classical transfer of the discs in T (increasing list) from X to Y via Z"""
    if not T: return []
    return H3(T[:-1],X,Z,Y)+[(T[-1],X,Y)]+H3(T[:-1],Z,Y,X)
SW={'N1':'N2','N2':'N1','E':'E','O':'O'}
def mirror(mv): return [(d,SW[x],SW[y]) for d,x,y in mv]
def reverse(mv): return [(d,y,x) for d,x,y in reversed(mv)]
ev=lambda n:[i for i in range(1,n+1) if i%2==0]
od=lambda n:[i for i in range(1,n+1) if i%2==1]
@functools.lru_cache(None)
def A(n):
    if n==0: return ()
    if n==1: return ((1,'N1','N2'),)
    return tuple(list(B(n-1))+[(n,'N1','N2')]+mirror(reverse(list(B(n-1)))))
@functools.lru_cache(None)
def B(n):
    if n==0: return ()
    if n==1: return ((1,'N1','O'),)
    if n%2==0: return tuple(list(C(n-1))+[(n,'N1','E')]+H3(ev(n-1),'N2','E','N1'))
    return tuple(list(D(n-1))+[(n,'N1','O')]+H3(od(n-1),'N2','O','N1'))
@functools.lru_cache(None)
def C(n):
    if n==0: return ()
    if n==1: return ((1,'N1','O'),)
    if n%2==0: return tuple(list(B(n-1))+[(n,'N1','N2')]+H3(ev(n-1),'E','N2','N1'))
    return tuple(list(B(n-2))+[(n-1,'N1','N2')]+H3(od(n-2),'O','N2','N1')+[(n,'N1','O')]+H3(od(n-2),'N2','O','N1')+H3(ev(n-2),'E','N2','N1'))
@functools.lru_cache(None)
def D(n):
    if n==0: return ()
    if n==1: return ((1,'N1','N2'),)
    if n%2==1: return tuple(list(B(n-1))+[(n,'N1','N2')]+H3(od(n-1),'O','N2','N1'))
    return tuple(list(B(n-2))+[(n-1,'N1','N2')]+H3(ev(n-2),'E','N2','N1')+[(n,'N1','E')]+H3(ev(n-2),'N2','E','N1')+H3(od(n-2),'O','N2','N1'))
def run(n,moves):
    pegs={'N1':list(range(n,0,-1)),'N2':[],'E':[],'O':[]}
    for d,x,y in moves:
        assert pegs[x] and pegs[x][-1]==d, "disc not on top of source"
        assert not pegs[y] or pegs[y][-1]>d, "larger on smaller"
        for p in (x,y): assert p in ('N1','N2') or (p=='E' and d%2==0) or (p=='O' and d%2==1), "parity rule"
        pegs[x].pop(); pegs[y].append(d)
    return {k:sorted(v) for k,v in pegs.items()}
NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 22
for n in range(1,NMAX+1):
    fin=[run(n,list(f(n))) for f in (A,B,C,D)]
    assert fin[0]=={'N1':[],'N2':list(range(1,n+1)),'E':[],'O':[]}
    assert fin[1]=={'N1':[],'N2':[],'E':ev(n),'O':od(n)}
    assert fin[2]=={'N1':[],'N2':ev(n),'E':[],'O':od(n)}
    assert fin[3]=={'N1':[],'N2':od(n),'E':ev(n),'O':[]}
    L=tuple(len(f(n)) for f in (A,B,C,D)); assert L==abcd(n), (n,L,abcd(n))
print("Algorithms 1-4 produce legal solutions of lengths a_n,b_n,c_n,d_n for all n <=",NMAX)
