"""812. Finite scalar records only, no field integration."""
from pathlib import Path
import math, json, cmath
p=Path(__file__).resolve().parents[1]
def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def unit(z):
    return z/abs(z)

def pair(z):
    return dict(x=z.real,y=z.imag)

def read(y,v):
    c=(y(0)-(y(-1)+y(1))/2)/(1-math.cos(v))
    s=(y(1)-y(-1))/(2*math.sin(v))
    return unit(complex(c,s))

def recover(f,g):
    l=f(-1)-f(-2)
    a=f(0)-f(-1)
    b=f(1)-f(0)
    r=f(2)-f(1)
    den=a*a+b*b
    w=math.acos((a*(l+b)+b*(a+r))/(2*den))
    z=read(f,w)**2*read(g,2*w).conjugate()
    return dict(w=w,den=den,**pair(z))

def ideal(sign):
    def f(j):
        return 2.4+sign*1.3*math.cos(-j*.53)
    def g(j):
        return .7+sign*.8*math.cos(-.91-2*j*.53)
    return recover(f,g)

def finite():
    k=8/15
    M=4096
    h=4*k*.53
    def theta(m,j):
        return m*M/(4*k*(1+j*h/M))+.91
    def f(j):
        return 2.4+1.3*math.cos(theta(1,j))
    def g(j):
        return .7+.8*math.cos(theta(2,j))
    r=recover(f,g)
    r['edge']=theta(1,-2)-theta(1,0)-2*.53
    r['drift']=M/(4*k*(1+.6/M))-M/(4*k)+k*.6/(2*k)**2
    r['fourth']=2*(.91+.6*1.25**2-.35*1.25**4)-(.91+.6*2*1.25**2-.35*4*1.25**4)
    r['scale']=4*math.pi*.9**2/(2*5)*(.6*.8/2)*1.25*(.7**2+.7*1.2)
    return r

def volume():
    d=.25
    L=40*math.pi/d
    v=1.1
    lam=1.3
    def integral(w,t):
        return cmath.exp(1j*w*t)*2*math.sin(w*d)/w
    def Z(t):
        return (2*integral(-L,t)+.5*cmath.exp(.91j)*integral(lam,t)
                +.5*cmath.exp(-.91j)*integral(-2*L-lam,t))
    f=Z(v)
    g=Z(2*v)
    return dict(first=abs(f),second=abs(g),**pair(unit(f)**2*unit(g).conjugate()))

def compute():
    def mismatch(q):
        return abs(cmath.exp(1j*(.91+math.pi-q*math.pi))-cmath.exp(.91j))
    return dict(positive=ideal(1),negative=ideal(-1),finite=finite(),volume=volume(),
                one=mismatch(1),even=mismatch(2),odd=mismatch(3))
