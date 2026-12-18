"""Checks the finite computations used in the proof of Conjecture 3 (proof.md, Section 6) and, independently,
the inequality min(b_n,c_n,d_n) >= h4_n itself for 7 <= n <= NMAX (default 5000)."""
import sys
from candidates import abcd
NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 5000
b=lambda n: abcd(n)[1]; c=lambda n: abcd(n)[2]; d=lambda n: abcd(n)[3]
for n in range(1,NMAX+1): abcd(n)       # fill cache iteratively
# Frame-Stewart numbers by the defining recurrence (2) of the paper
h4=[0]
for n in range(1,min(NMAX,400)+1): h4.append(min(2*h4[k]+2**(n-k)-1 for k in range(n)))
# for larger n use the classical increment description (increments 2^k repeated k+1 times); cross-checked on n<=400
h4b=[0]; k=0; cnt=0
while len(h4b)<=NMAX:
    h4b.append(h4b[-1]+2**k); cnt+=1
    if cnt==k+1: k+=1; cnt=0
assert h4==h4b[:len(h4)]
# (S1) Lemma 1 identities of the paper used in the proof, checked from the defining recurrences
for k in range(1,NMAX//2-2):
    assert c(2*k)==b(2*k-1)+2**(k-1) and c(2*k+1)==b(2*k-1)+5*2**(k-1)-1
    assert d(2*k)==b(2*k-2)+3*2**(k-1)-1 and d(2*k+1)==b(2*k)+2**k
    if k>=3: assert b(2*k)==b(2*k-6)+19*2**(k-3)-2 and b(2*k+1)==b(2*k-5)+27*2**(k-3)-2
print("identities (18)-(21) of the paper hold for all indices <=",NMAX)
# (S2) base window: e_j = b_j - 2 b_{j-4} >= 15 for 7 <= j <= 12
e=lambda j: b(j)-2*b(j-4)
print("e_j for j=7..12:",[e(j) for j in range(7,13)]); assert all(e(j)>=15 for j in range(7,13))
# (S3) base cases of the induction: 7 <= n <= 10
print("n, (b,c,d), h4:",[(n,(b(n),c(n),d(n)),h4[n]) for n in range(7,11)]); assert all(min(b(n),c(n),d(n))>=h4[n] for n in range(7,11))
# independent brute check of every step and of the final statement
assert all(e(j)>=15 for j in range(7,NMAX+1))
assert all(x(n)>=2*x(n-4)+15 for n in range(9,NMAX+1) for x in (b,c,d))
assert all(h4b[n]<=2*h4b[n-4]+15 for n in range(4,NMAX+1))
bad=[n for n in range(7,NMAX+1) if min(b(n),c(n),d(n))<h4b[n]]
print("violations of min(b_n,c_n,d_n) >= h4_n for 7 <= n <= %d:"%NMAX,bad)
print("small n (n, min(b,c,d), h4):",[(n,min(b(n),c(n),d(n)),h4[n]) for n in range(1,8)])
