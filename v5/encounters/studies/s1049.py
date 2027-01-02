from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
a,k,R,c=.6,.5,4.,3.8
omega=math.sqrt(1-k*k)
P=math.pi/omega
turn=P/2
u=(k/omega/math.cosh(k*R))**2
eta=.14
xi=-.004

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def parent(x):
    return 4*np.arctan(np.exp(k*x))

def mask(x):
    y=np.zeros_like(x)
    sub=np.abs(x)<1
    y[sub]=np.exp(1-1/(1-x[sub]**2))
    return y

def flux(t):
    return (2/k*math.tanh(k*R)*u*omega*np.sin(2*omega*t)/
            (1+u*np.sin(omega*t)**2)**2)

def quadrature():
    x,w=leggauss(96)
    def mass(b):
        return a*b*(w @ (1-np.cos(parent(b*x))))
    m=mass(R)
    demand=4*a/k*(math.tanh(k*(R+P))-math.tanh(k*R))
    delta=m*u/(1+u)
    incoming=-2*a*P/4*(w @ flux(P*(x+3)/4))
    return [m/(4*a/k)/(1+u),delta,demand,4*a/k-m,
            max(abs(m-4*a/k*math.tanh(k*R)),abs(delta-incoming),
                abs(demand-(mass(R+P)-m)))]

def wall(n,xi,end=None):
    # Two time levels. Reflection across the normalized side sum.
    dt=(turn if end is None else end)/n
    extra=n//512 if end is None else 0
    radius=n+extra+2
    x=R+np.arange(-radius,radius+1)*dt
    angles=parent(x)[None,:]+np.array([0.,xi])[:,None]*mask((x-R-turn)/eta)
    first=np.zeros((2,len(x),3))
    first[:,:,0]=1.
    second=np.stack((np.full_like(angles,math.cos(dt)),np.cos(angles)*math.sin(dt),
                     np.sin(angles)*math.sin(dt)),axis=2)[:,1:-1]
    result=[]
    for j in range(2,n+extra+1):
        axis=second[:,2:]+second[:,:-2]
        prev=first[:,2:-2]
        scale=2*np.sum(axis*prev,axis=2)/np.sum(axis*axis,axis=2)
        first,second=second,scale[:,:,None]*axis-prev
        if j==n or j==n+extra:
            mid=second.shape[1]//2
            slope=(second[:,mid+1]-second[:,mid-1])/(2*dt)
            result.extend(np.cross(second[:,mid],slope)[:,2].tolist())
    return result

def match(xi):
    x,w=leggauss(128)
    def value(center,width,d):
        f=parent(center+width*x)
        b=mask(x)
        delta=np.exp(1j*f)*np.expm1(1j*d*b)
        der=1j*np.exp(1j*(f+d*b))*b
        return width*(w @ delta),width*(w @ der)
    q=value(R+turn,eta,xi)[0]
    A=B=0.
    for j in range(8):
        v,r=value(9.6,.6,A)
        z,s=value(11.6,.7,B)
        e=q+v+z
        det=r.real*s.imag-s.real*r.imag
        A-=(e.real*s.imag-e.imag*s.real)/det
        B-=(e.imag*r.real-e.real*r.imag)/det
    return [abs(q),A,B,abs(det),abs(q+value(9.6,.6,A)[0]+value(11.6,.7,B)[0])]

def compute_data(first=False):
    d=xi if first else xi/20
    step=turn/(512 if first else 65536)
    def pair(n):
        if first:
            return wall(n,d)
        return wall(n,d,turn)+wall(n,d,turn+step)
    lo,hi=pair(512),pair(1024)
    return {key:list(map(float,items)) for key,items in dict(
        price=quadrature(),control=match(d),
        turn=hi+[max(abs(x-y) for x,y in zip(lo,hi)),
                 max(abs(hi[0]),abs(hi[2]-flux(turn+step)))]).items()}

replay_data = compute_data
