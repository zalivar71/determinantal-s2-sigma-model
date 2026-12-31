import json
import math
from pathlib import Path

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, ensure_ascii=False, sort_keys=True, allow_nan=False, indent=2)+'\n'


def compute_data():
    m=2.
    f=(m,1.,-2.)
    s=(m,-.5,1.25)
    h,k=math.hypot(*f),math.hypot(*s)
    U=tuple(v/h for v in f)
    V=tuple(v/k for v in s)
    jet=[h*k*math.dist(U,V)**2/4, m*m*math.dist(f,s)**2/(4*h*k)]
    # two sites, half the prescribed mass at each, T=diag(1,4,9)
    H=1.5
    vol=4*math.pi/18
    r=(H/(2*m*m*vol))**(1/3)
    coeff=.3*H*r*r
    patch=[]
    for eta in (.008,.001):
        patch.extend([m*m/eta,eta**(1/3)*r,eta**(2/3)*coeff])
    x=.9
    mean=.25
    def endpoint(n):
        pos=(mean+n)/(x+n)
        return (pos,1-pos,0.) if n==.25 else (pos,0.,1-pos)
    a,b=endpoint(.25),endpoint(.75)
    def mass(g):
        u=(.028125-g)/.08125
        return [(1-u)*a[i]+u*b[i] for i in range(3)]
    def dot(v,w):
        return sum(i*j for i,j in zip(v,w))
    ref=mass(0.)
    c=[v**(-2/3) for v in ref]
    def cost(g):
        return dot(c,[v**(5/3) for v in mass(g)])
    vals=[]
    for g in (-.0125,0.,.0125):
        h0=mass(g)
        vals.extend((sum(h0),dot(h0,(.9,-.25,-.75)),
                     dot(h0,(.275,.5625,.6875)),dot(h0,(.2475,-.140625,-.515625))))
    q=[cost(g) for g in (-.0125,0.,.0125)]
    slope=[(a[i]-b[i])/.08125 for i in range(3)]
    D=10/9*dot(c,[v*v for v in slope])
    controls=[5/3*sum(slope),5/3*slope[1],5/3*slope[2]]
    return dict(jet=jet,patch=patch,moments=vals,price=q,
                extra=[max(q)-q[1],D*.025**2/8],directions=controls)

replay_data = compute_data
