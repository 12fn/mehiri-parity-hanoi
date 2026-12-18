"""Finite checks for Theorem G of proof.md (Section 5b) and comparison with the exact Dir/Det values of ./boundary.
usage: python3 theoremG_check.py out/boundary_28.txt [NMAX]"""
import sys,re
from fractions import Fraction as F
from candidates import abcd
NMAX=int(sys.argv[2]) if len(sys.argv)>2 else 5000
for n in range(NMAX+1): abcd(n)
b=lambda n: abcd(n)[1]
# (G.a) b_{2k} <= (19/7) 2^k and b_{2k+1} <= (27/7) 2^k
assert all(b(2*k)<=F(19,7)*2**k and b(2*k+1)<=F(27,7)*2**k for k in range(NMAX//2))
# (G.b) b_{2k+1} <= 2^{k+2}-3 and b_{2k} <= 3*2^k-3
assert all(b(2*k+1)<=2**(k+2)-3 and b(2*k)<=3*2**k-3 for k in range(NMAX//2))
print("small cases used in the proof: b_1,b_3,b_5,b_7,b_9 =",[b(j) for j in (1,3,5,7,9)],"<=",[2**(k+2)-3 for k in range(5)],
      "; b_0,b_2,b_4,b_6 =",[b(j) for j in (0,2,4,6)],"<=",[3*2**k-3 for k in range(4)])
# (G.c) delta_n = b_{n-1} + 2^{floor((n-1)/2)+1} - b_n >= 1
dl=lambda n: b(n-1)+2**((n-1)//2+1)-b(n)
assert all(dl(n)>=1 for n in range(1,NMAX+1)); print("delta_1..delta_6 =",[dl(n) for n in range(1,7)])
print("candidate-sequence inequalities of Theorem G hold for all indices <=",NMAX)
ok=True; nmax=0
for line in open(sys.argv[1]):
    m=re.match(r"n=(\d+) ([abcd]) direct=(\d+) detour=(\d+)",line)
    if not m: continue
    n=int(m.group(1)); o=m.group(2); di=int(m.group(3)); de=int(m.group(4)); nmax=max(nmax,n)
    # exact optimum B_{n-1} is known from the same file to equal b_{n-1} (Theorem B), so the identities can be compared numerically
    if o=='b' and de!=b(n-1)+2**((n-1)//2+1): ok=False; print("Det_b formula mismatch",line)
    if o=='c' and n%2==0:
        k=(n-2)//2
        if di!=b(n-1)+2**k or de<5*2**k-2: ok=False; print("G(i) mismatch",line)
    if o=='d' and n%2==1:
        k=(n-1)//2
        if di!=b(n-1)+2**k or de<4*2**k-2: ok=False; print("G(ii) mismatch",line)
    if o=='a' and di!=2*b(n-1)+1: ok=False; print("Dir_a mismatch",line)
print("exact Dir/Det values of boundary (n <= %d) consistent with Theorem G: %s"%(nmax,ok))
