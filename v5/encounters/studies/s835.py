from fractions import Fraction as Q
import json
from pathlib import Path
from math import hypot,sqrt

p=Path(__file__).resolve().parents[1]
a,b=Q(3,5),Q(4,5)


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(v,w):
    return sum(i*j for i,j in zip(v,w))


def calc(g,h,p1,p2,scale):
    # Rational inputs, floating point after the square root.
    c=1+dot(g,g)
    d=1+dot(h,h)
    r=dot(g,h)
    m2=c*d-r*r
    B2=(c-1)*(d-1)-r*r
    H=sqrt(m2+c*p1*p1+2*r*p1*p2+d*p2*p2)
    L=(d+p1*p1)/H
    k=(-r+p1*p2)/H
    V=(r*p1+d*p2)/H
    w=H-float(b+a*scale*p1)
    residual=w*w-float(B2)
    for x,y in zip(g,h):
        S=-x*p1-y*p2
        j=-scale*(L*x+k*y)
        residual-=(S-a*j)**2+(scale*x+b*j)**2
    squares=(L-b-a*p1)**2+(k-a*p2)**2+(V-b*p2)**2
    return (residual-squares if scale==1 else residual)/(w*w)


def cycle(t,u,sign,static=False):
    # Up-ramp length t^2, return length 1. Integral of the slope is exactly zero.
    W=J=Gamma=0.
    for width,slope in ((t*t,sign/t),(1,-sign*t)):
        q=float(a)/hypot(float(b),slope) if static else u if width<1 else float(a/b)
        h=hypot(1,q)*hypot(1,slope)
        J-=width*slope*q
        Gamma-=width*slope*h/(1+slope*slope)
        if width<1:
            first=Gamma
        W+=width*(h-b-a*q)
    return [(J-a*Gamma)/W,b*Gamma/W,b*first/W]


def compute_data():
    g=(7,-11,3)
    h=(4,9,-2)
    u=Q(13,2)
    v=Q(-7,3)
    diff=calc(g,h,u,v,1)
    rot=calc(h,tuple(-x for x in g),v,-u,1)
    s=1.e-5
    x,y=1.,-float((1-a)/b)
    J=x+a*y/b
    return dict(square=[diff,rot],inside=[calc(g,h,u,v,Q(2,5)),calc(g,h,u,v,0)],
                pair=cycle(s,1.5,1)+cycle(s,1.5,-1),
                still=cycle(s,0,1,True),difference=(J-y/b)/hypot(x,y))

replay_data = compute_data
