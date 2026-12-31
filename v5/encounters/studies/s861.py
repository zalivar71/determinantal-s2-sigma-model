from pathlib import Path
from math import sin, cos, pi, asin
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def deletion():
    # Integral of cos(s cos u), then minus its s derivative.
    a=b=0.
    for i in range(48):
        x=cos(pi*(i+.5)/48)
        a+=cos(pi*x)/48
        b+=x*sin(pi*x)/48
    f,v,g=pi*a/2,(a-pi*b+1)/2,(-1-a)/2
    return [a,b,f,v,g,(f*f+v*v+g*g)/2,-v*g,-v*g+(1-v)*(1+g)]


def turn():
    from cmath import phase,exp
    row=[]
    for s in (.13,pi,5.):
        x,y=-sin(s),cos(s)
        c=-2*(-x*sin(s)+y*cos(s))/(1+x*x+y*y)
        row.extend([c*cos(s)+y,c*sin(s)-x])
    d=.125
    for s in (.7,2.4):
        z=2j*exp(1j*s)
        w=z*(1-d*d+1j*d*(1-d*d)**.5)
        row.extend([abs(w-z),phase(w/z)])
    # Constant density with flux u through [l,r] translating and growing.
    l,r,u,vl,vr=-2,4,.25,.5,-.75
    mid=(l+r)/2
    edge=((r-mid)*(u-vr)-(l-mid)*(u-vl))/(r-l)
    return row+[edge,u-edge]


def size(offset):
    a=[(offset-1+2j,3),(offset+2-1j,1)]
    b=[(offset-2j,2),(offset+1+1j,3)]
    def stats(x):
        m=sum(w for z,w in x)
        c=sum(w*z for z,w in x)/m
        return m,c,sum(w*abs(z-c)**2 for z,w in x)/m
    m,x,s=stats(a)
    n,y,t=stats(b)
    return [abs(x-y)**2,s,t,sum(w*v*abs(z-q)**2 for z,w in a for q,v in b)/(m*n)]


def compute_data():
    return dict(jet=deletion(),turn=turn(),width=size(0)+size(8-5j))

replay_data = compute_data
