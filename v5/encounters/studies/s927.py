from pathlib import Path
import json
import sympy as sp
from math import sin, cos, tan

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def zero(*args):
    out=[]
    for a in args:
        b=sp.trigsimp(sp.factor(a))
        if b!=0:
            raise ValueError(b)
        out.append(0)
    return out

def compute_data():
    d={}
    x,q,R,h=sp.symbols('x q R h',positive=True)
    for k in (1,-1):
        sphere=k==1
        H=1+q*q
        b=q if sphere else h
        qp=-3*H if sphere else -3*h*q
        hp=-3*h*q if sphere else -3*q*q
        def ds(f):
            return sp.diff(f,q)*qp+sp.diff(f,R)*R*b+sp.diff(f,h)*hp
        def lap(f):
            return sp.diff(f,x,2)+2*sp.diff(f,x)*(sp.cot(x) if sphere else sp.coth(x))
        def red(f):
            return sp.factor(sp.expand(f).subs(h**2,H))
        weight=H if sphere else q*q
        Z=R*h*(sp.cos(x) if sphere else 1)
        M=q*q-H*sp.sin(x)**2 if sphere else q*q
        # unit phase shift, then real and imaginary parts for R exp(i theta)
        theta_s=R*q*(sp.cos(x) if sphere else 1)
        theta_x=-R*sp.sin(x) if sphere else sp.Integer(0)
        lap_theta=lap(R*sp.cos(x)) if sphere else 0
        d['sphere' if sphere else 'hyperbolic']=zero(
            red((ds(ds(Z))-lap(Z)+(k-10*weight)*Z)/Z),
            red(ds(ds(R))/R+k+2*weight+R*R*M-theta_s**2+theta_x**2),
            red(2*b*theta_s+ds(theta_s)-lap_theta))
    t,r=sp.symbols('t r')
    D=t*t-r*r
    d['kernel']=zero(*[sp.diff(r*D**j,t,2)-sp.diff(r*D**j,r,2)-4*j*(j+1)*r*D**(j-1)
                       for j in (1,2,3)],2*sp.diff(r/(8*sp.pi),r)-1/(4*sp.pi))
    a=.12
    L=100000
    A,B=2.,1.
    si,sb,sf=-a/2,A/L,5*a/12
    ui=a-3*si
    uf=a-3*sf
    width=B/L+sb-si
    start=(sin(ui)**2-sin(a+width)**2)/cos(ui)**2
    end=(sin(uf)**2-sin(a)**2)/cos(uf)**2
    edge=a-(sf-sb+B/L)
    d['signs']=[start,end,edge,min((3*A-B)/L,2*a-4*sf+(A-B)/L)]
    def lower(gap):
        return L**2*cos(a)**(2/3)*sin(edge)*sin(gap)-2/cos(a)**2
    d['lower']=[lower(d['signs'][3]),lower(min(sf/2,2*a-4*sf))]
    T=sin(ui)*cos(ui)**(1/3)
    obs=sin(a)*cos(uf)**(1/3)+1/L
    dt_upper=(sf-si)/cos(ui)**(2/3)
    d['access']=[T-obs-dt_upper,T-sin(a+width)*cos(ui)**(1/3),
                 sf-si-width-a/48,(2*sf/3)**2-(sf/3-sb+B/L+a/48)**2]
    d['rotation']=[cos(L*cos(uf)**(1/3)*cos(a)),end]
    return d

replay_data = compute_data
