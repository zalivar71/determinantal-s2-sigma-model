from pathlib import Path
from fractions import Fraction as F
from math import sqrt,pi
from itertools import permutations
import json

p=Path(__file__).resolve().parents[1]
a=F(3,5)
b=F(4,5)


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def startup():
    q0=a/b
    q1=1/b
    h0=1/b
    h1=q0*q1/h0
    h2=(q1*q1-h1*h1)/(2*h0)
    d0=h0-a*q0
    d1=h1-a*q1
    v1=(q1-a*h1)/d0
    v2=(-a*h2-v1*d1)/d0
    return [float(v) for v in (h1,h2,v1,v2)]


def strength():
    v=[1,1,-1]
    result=0
    for i,j,k in permutations(range(3)):
        result-=(-1+v[i]*v[k])*(-1+v[j]*v[k])
    return result


def cone(L,u,v,sigma):
    # Receiver at zero. Independent radii are r and d1.
    t=L+sigma
    r=(t-u)/2
    d=t-r-v
    cosine=(L*L+r*r-d*d)/(2*L*r)
    jacobian=abs(-.5*((d/(r*L))))
    factor=2*pi*r*jacobian/(4*pi)
    return [cosine,factor,L**3*strength()*factor/(r*r*d)]


def mult(p1,p2):
    out=[F(0)]*(len(p1)+len(p2)-1)
    for i,x in enumerate(p1):
        for j,y in enumerate(p2):
            out[i+j]+=x*y
    return out


def diff(poly):
    return [k*poly[k] for k in range(1,len(poly))]


def integral(poly,x,y):
    return sum(F(v,k+1)*(y**(k+1)-x**(k+1)) for k,v in enumerate(poly))


phi=[1,0,-3,0,3,0,-1]


def overlap():
    def cross(p1,p2,d):
        if abs(d)>=2:
            return 0
        if d:
            raise ValueError('only coincident or disjoint lobes')
        return integral(mult(diff(p1),diff(p2)),-1,1)
    def pair(offset,square):
        total=F(0)
        for i,k in ((0,1),(4,-1)):
            for j,h in ((0,1),(-4,-1)):
                coefficient=-a/2 if square else h
                total+=k*coefficient*cross(phi,mult(phi,phi) if square else phi,i-j-offset)
        return float(total)
    return [pair(d,even) for d in (0,16) for even in (False,True)]


def window(sigma,q):
    # Difference of cap traces, integration over the transverse delay.
    value=F(0)
    for z,sgn in ((F(1,2),1),(F(-1,2),-1)):
        for center,height in ((0,1),(4,-1)):
            x=sigma+z-center
            lo,hi=max(-1,x-q),min(1,x)
            if hi>lo:
                value+=sgn*height*integral(diff(phi),lo,hi)
    return float(value)


def compute_data():
    ic=overlap()[0]
    shape=[window(x,q) for x,q in [(0,F(1,8)),(4,F(1,8)),(0,2),(F(1,4),2)]]
    L=64
    single=-float(a)*2*pi*shape[-1]
    mixed=-8*ic*single/L**2
    return dict(start=startup(),source=strength(),cone=cone(32,0,-1,0)+cone(64,1,-1,2),
                overlap=overlap(),window=shape,delay=[single,mixed])

replay_data = compute_data
