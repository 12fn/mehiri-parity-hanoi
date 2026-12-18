"""Candidate sequences of Mehiri (arXiv:2510.22361v2, Proposition 1) and conjectured counts (Conjecture 4)."""
import functools, sys
sys.setrecursionlimit(100000)
def h3(k): return 2**k-1
@functools.lru_cache(None)
def abcd(n):
    if n==0: return (0,0,0,0)
    if n==1: return (1,1,1,1)
    b1=abcd(n-1)[1]; c1=abcd(n-1)[2]; d1=abcd(n-1)[3]; b2=abcd(n-2)[1]
    a=2*b1+1
    if n%2==0:
        b=c1+h3((n-1)//2)+1; c=b1+h3((n-1)//2)+1; d=b2+3*h3((n-2)//2)+2
    else:
        b=d1+h3((n-1)//2)+1; c=b2+2*h3((n-1)//2)+h3((n-2)//2)+2; d=b1+h3((n-1)//2)+1
    return (a,b,c,d)
@functools.lru_cache(None)
def nu_b(n):
    if n<=3: return 1
    if n==4: return 3
    return (2 if n%2==0 else 3)*nu_b(n-3)
def nu(n):
    """(nu_a,nu_b,nu_c,nu_d) as conjectured in Conjecture 4, n>=1"""
    na=nu_b(n-1)**2
    nc=nu_b(n-1) if n%2==0 else 2*nu_b(n-2)
    nd=3*nu_b(n-2) if n%2==0 else nu_b(n-1)
    return (na,nu_b(n),nc,nd)
