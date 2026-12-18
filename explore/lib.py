import numpy as np, subprocess, os, functools
HERE=os.path.dirname(os.path.abspath(__file__))
import tempfile
TMP=os.environ.get('MEHIRI_TMP', os.path.join(tempfile.gettempdir(), 'mehiri-dist'))
os.makedirs(TMP,exist_ok=True)
def enc(digs):  # digs[i] = digit of disc i+1
    return sum(d*3**i for i,d in enumerate(digs))
def dec(v,n): return [(v//3**i)%3 for i in range(n)]
def dist(n,src,wo=1,we=1):
    f=f'{TMP}/{n}_{src}_{wo}_{we}.bin'
    if not os.path.exists(f): subprocess.check_call([os.path.join(HERE,'dist'),str(n),str(src),f,str(wo),str(we)])
    return np.fromfile(f,dtype=np.uint32)
def targets(n):
    a=enc([2]*n); b=enc([1]*n); c=enc([1 if (i+1)%2 else 2 for i in range(n)]); d=enc([2 if (i+1)%2 else 1 for i in range(n)])
    return a,b,c,d
def h(k): return 2**k-1 if k>=0 else 0
@functools.lru_cache(None)
def conj(n):
    if n==0: return (0,0,0,0)
    if n==1: return (1,1,1,1)
    b1=conj(n-1); b2=conj(n-2)
    a=2*b1[1]+1
    if n%2==0:
        b=b1[2]+h((n-1)//2)+1; c=b1[1]+h((n-1)//2)+1; d=b2[1]+3*h((n-2)//2)+2
    else:
        b=b1[3]+h((n-1)//2)+1; c=b2[1]+2*h((n-1)//2)+h((n-2)//2)+2; d=b1[1]+h((n-1)//2)+1
    return (a,b,c,d)
