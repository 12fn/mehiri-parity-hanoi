from lib import *
for n in range(1,13):
    D=dist(n,0); T=targets(n); print(n,[int(D[t]) for t in T],conj(n))
    # weighted split
    D1=dist(n,0,1000,1001); D2=dist(n,0,1001,1000)
    for nm,t in zip('abcd',T):
        x=int(D1[t]); e1=x-1000*int(D[t]); y=int(D2[t]); o2=y-1000*int(D[t])
        print('   ',nm,'tot',int(D[t]),'min-even among opt',e1,'min-odd among opt',o2, 'sum', e1+o2)
