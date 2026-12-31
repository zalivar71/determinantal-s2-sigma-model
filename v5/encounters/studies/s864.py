from pathlib import Path
from math import cos,pi,sqrt,fsum
from itertools import combinations
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def nodes(n):
    def pair(x):
        a,b=1.,x
        for j in range(2,n+1):
            a,b=b,((2*j-1)*x*b-(j-1)*a)/j
        return b,n*(a-x*b)/(1-x*x)
    for i in range(n):
        x=cos(pi*(i+.75)/(n+.5))
        for _ in range(7):
            a,b=pair(x)
            x-=a/b
        yield x,2/((1-x*x)*pair(x)[1]**2)


def wave(n):
    z=list(nodes(n))
    k=fsum(w*((1-x*x)**3*(1-9*x*x))**2 for x,w in z)**-.5
    for x,w in z:
        h=1-x*x
        yield x,w,(k*x*h**4,k*h**3*(1-9*x*x),-24*k*x*h**2*(1-3*x*x))


def q(a,b,r):
    m=a[0]+b[0]
    t=(a[1]+b[1])/r
    g=(-a[1]+b[1]-m/r)/r
    tt=(a[2]+b[2])/r
    tr=(-a[2]+b[2]-t)/r
    rr=tt-2*g/r
    return -r*(t*t*tt-2*t*g*tr+g*g*rr)


def direct(mid,n):
    z=list(wave(n))
    blank=(0,0,0)
    def val(x,y,a,b,w,j):
        r=mid+(y-x)/2
        v=q(blank,b,r) if j else q(a,b,r)-q(a,blank,r)
        return -mid**3/2*w*a[1]*v
    return [fsum(val(x,y,a,b,u*v,j) for x,u,a in z for y,v,b in z) for j in (0,1)]


def compute_data(include_empty=False):
    rings='ABCDEF'
    r=dict(zip(rings,[0,10,20,110,120,130]))
    t=140
    final=''.join(sorted(rings,key=lambda i:r[i]+(t if i in 'ABD' else -t)))
    edges={i+j:(r[j]-r[i])/2 for i in 'ABD' for j in 'CEF' if r[j]>r[i]}
    def read(g,region):
        return sum((int(j in region)-int(i in region)) for i,j in edges if i in g and j in g)
    cuts=[]
    intact=[]
    for k in range(6 if include_empty else 5):
        for subset in combinations(rings[1:],k):
            g='A'+''.join(subset)
            if all((i in g)==(j in g) for (i,j),time in edges.items() if time<20):
                intact.append(g)
            if len(g)==3:
                other=set(rings)-set(g)
                cuts.append([read(rings,s)-read(g,s)-read(other,s) for s in ('EFAB','CD','A','E')])
    return dict(order=[final,*intact],times=list(edges.values()),cuts=cuts,
                jets=direct(64,24)+direct(4096,24))

replay_data = compute_data
