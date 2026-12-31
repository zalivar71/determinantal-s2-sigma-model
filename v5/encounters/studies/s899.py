from pathlib import Path
import json
from math import sin,cos,tanh,cosh,sinh,exp,atan,pi,sqrt,expm1

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def gauge(axis,angle):
    # First column of the unitary rotation, then the 11 element of H
    x=cos(angle/2)
    y=(-1j if axis==1 else 1)*sin(angle/2)
    return abs(x)**2-abs(y)**2

def example(k,L):
    v=sqrt(1-k*k)
    T=pi/(4*v)
    z=k*L
    h=1/cosh(z)
    t=tanh(z)
    m=k*sin(v*T)/v
    y=m*h
    yt=k*cos(v*T)*h
    yx=-k*t*y
    def second(d,dd):
        return 2*dd/(1+y*y)-4*y*d*d/(1+y*y)**2
    residual=second(yt,-v*v*y)-second(yx,k*k*(2*t*t-1)*y)
    theta=2*atan(y)
    C=cos(theta)
    g=pi+2*atan(v*sinh(z))
    slope=2*v*k*cosh(z)/(1+(v*sinh(z))**2)
    density=1-C*(t*t*C-h*h)
    outside=4/k*(1-t/sqrt(1+(k*h/v)**2))
    bound=2*v*v*k*exp(-2*z)
    return [residual,g,slope,density,outside,bound]

def compute_data():
    tau=5*pi/6
    # pi rotation around x, then reflection normal to u(tau)
    x,y,z=2,-3,-5
    d=-x*sin(tau)+y*cos(tau)
    rotation=[x+2*d*sin(tau),y-2*d*cos(tau),z]
    modes=[sum((2*j+1)<length for j in range(4)) for length in (1,2,3,4,5)]
    # direct evaluation of (3) at a quiet endpoint
    edge=[(2/(expm1(k*3)/k if k else 3))**2 for k in (0,1e-10,.6)]
    return dict(rotation=rotation,gauge=[gauge(1,2.1),gauge(2,1.3*.8)],
                modes=modes,slow=example(.8,1.25),fast=example(.6,2),edge=edge)

replay_data = compute_data
