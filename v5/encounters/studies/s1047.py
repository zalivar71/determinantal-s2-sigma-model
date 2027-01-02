from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
l,h,D,t1=2.,.5,2.,6.

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(q):
    d=1-q*q
    f=np.exp(1-1/d)
    a=-2*q/d**2
    return f,a*f,(a*a-2/d**2-8*q*q/d**3)*f

def source(x,f,g,b):
    return (-4*f*g*g-f*f*b)/x**4+6*f*f*g/x**5-2*f**3/x**6

def test(n):
    q,w=leggauss(n)
    f,g,b=bump(q)
    I=w @ (f*g*g)
    C=math.pi*I**2*(D-h)
    j,k=leggauss(12)
    def tail(R,y):
        x=R+(q+y)/2
        B=w @ (-.5*f*g*g/x**4+f**3/(3*x**6))
        Y=q[:,None]+(y-q[:,None])*(1+j)/2
        S=source(R+(q[:,None]+Y)/2,f[:,None],g[:,None],b[:,None])
        z=w @ ((y-q)*(S @ k))/8
        return z,B
    R,y=15.,9.
    x=R+(q+y)/2
    ut=-g/x
    ur=g/x-f/x**2
    utt=b/x
    utr=-b/x+g/x**2
    urr=b/x-2*g/x**2+2*f/x**3
    alt=x*(2*ut*ur*utr-ut*ut*utt-ur*ur*urr)
    expanded=source(x,f,g,b)
    z,B=tail(R,y)
    dt=1.e-4
    bp=(tail(R,y+dt)[0]-tail(R,y-dt)[0])/(2*dt)
    # Opposite lobes on separated intervals in q.
    nullI=0.
    nullB=0.
    for sign in (-1,1):
        radius=R+(q+2*sign+y)/2
        nullI+=sign*(w @ (f*g*g))
        nullB+=sign*(w @ (-.5*f*g*g/radius**4+f**3/(3*radius**6)))
    errors=[np.max(abs(alt-expanded))*R**4,abs(B-w @ expanded/4)*R**4,
            abs(bp-B)*R**4,abs(nullI),abs(nullB)*R**4]
    def bounds(R):
        def read(x,t):
            z,B=tail(R,x+t)
            a=B*R**4
            c=(B-z/(R+x))*R**4
            return np.array([4*math.pi*a*c,2*math.pi*(a*a+c*c)])
        def integral(d,fn):
            return sum(weight*fn((u+1)*d/2) for u,weight in zip(j,k))*d/2
        gain=integral(D,lambda t:read(l,t1+t)[0])
        layer=integral(h,lambda x:read(l+x,t1)[1])
        edge=integral(D-h,lambda x:read(l+h+x,t1)[1])
        return [(gain-layer)/C,edge/C]
    return np.array([I,C]+errors+sum([bounds(r) for r in (64.,512.,4096.)],[]))

def compute_data():
    lo,hi=test(96),test(144)
    return dict(control=hi[2:7].tolist(),limits=hi[7:].tolist(),
                scale=hi[:2].tolist()+[float(max(abs(hi-lo)))])

replay_data = compute_data
