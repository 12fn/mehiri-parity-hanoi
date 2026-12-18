"""Reads the output of ./boundary and checks, for every n present:
   Conjecture 2: min(direct,detour) equals the candidate value;  Conjecture 1: direct < detour;  Conjecture 4: count (when present).
   usage: python3 check_boundary.py out/boundary_28.txt"""
import sys,re
from candidates import abcd,nu
ok2=ok1=ok4=True; nmax=0; n4=[]; viol4=[]
for line in open(sys.argv[1]):
    m=re.match(r"n=(\d+) ([abcd]) direct=(\d+) detour=(\d+)(?: count=(\d+))?",line)
    if not m: continue
    n=int(m.group(1)); o='abcd'.index(m.group(2)); di=int(m.group(3)); de=int(m.group(4)); nmax=max(nmax,n)
    if min(di,de)!=abcd(n)[o]: ok2=False; print("Conjecture 2 FAILS at",line.strip())
    if not di<de:
        ok1=False; print("Conjecture 1 fails (direct >= detour) at",line.strip())
    if m.group(5) is not None:
        n4.append(n)
        if int(m.group(5))!=nu(n)[o]: ok4=False; viol4.append((n,m.group(2),int(m.group(5)),nu(n)[o]))
print("largest n in file:",nmax)
print("Conjecture 2 (optimum = candidate) for all n <= %d: %s"%(nmax,ok2))
print("Conjecture 1 (direct < detour, i.e. disc n moves exactly once in every optimal solution) for all n <= %d: %s"%(nmax,ok1))
if n4:
    print("Conjecture 4 (number of optimal solutions) for all n <= %d: %s"%(max(n4),ok4))
    for v in viol4: print("   count mismatch n=%d objective %s: computed %d, conjectured %d"%v)
