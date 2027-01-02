from pathlib import Path
import math as m
import json
import numpy as np
p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def state(t,z,fn):
    sig=np.array(z,dtype=float)
    for _ in range(8):
        U,V,A,B=fn(t+sig,t-sig)
        sig=sig+(2*z-A-B)/(U-V)
    U,V,A,B=fn(t+sig,t-sig)
    h=2/(U-V)
    mom=h*(U+V)/2
    k=1+(mom*mom-1)/h
    return h,mom,k,sig,(A-B)/2

def smooth(a,b):
    H=1/(1-(a+b)/4)
    P=(b-a)*H/4
    def fn(r,s):
        u=2*m.pi/H
        return (1-a*np.sin(u*r)**2,-1+b*np.sin(u*s)**2,
                (1-a/2)*r+a*np.sin(2*u*r)/(4*u),
                (-1+b/2)*s-b*np.sin(2*u*s)/(4*u))
    return H,P,fn

def checks():
    a,b=.32,.54
    H,P,fn=smooth(a,b)
    # Periodic quadrature on a moving cut. Perturbed cuts need end weights.
    x,v=np.polynomial.legendre.leggauss(112)
    t=H*(1+x)/2
    for z0,q in [(.05,.0),(.13,.04),(.43,-.02)]:
        z=z0+P*t/H+q*np.sin(2*m.pi*t/H)
        u=P/H+q*(2*m.pi/H)*np.cos(2*m.pi*t/H)
        def totals(fn):
            h,r,k,*_=state(t,z,fn)
            return H/2*np.array([v @ (r-u*(h-1)),v @ (k-u*r)])
        h,r,k,*_=state(0.,z0,fn)
        M=np.array([[-r,h],[1-k,r]])
        change=[]
        for da,db in [(1,0),(0,1)]:
            step=1e-5
            w,j,f=smooth(a+da*step,b+db*step)
            y,l,g=smooth(a-da*step,b-db*step)
            dI=(totals(f)-totals(g))/(2*step)
            dY=np.array([w-y,j-l])/(2*step)
            change.append(max(abs(dI-M @ dY)))
        yield list(map(float,[abs(np.linalg.det(M)+1),max(abs(totals(fn)-[P,H-1])),*change]))

def bump(x):
    y=np.clip(x,0.,1.)
    a=2*m.pi*y
    val=np.sin(a)**6
    integ=(10*y-15*np.sin(2*a)/(4*m.pi)+6*np.sin(4*a)/(8*m.pi)-np.sin(6*a)/(12*m.pi))/32
    return val,integ

def clock(n,eps):
    # Four neighbouring copies are enough for the measured windows.
    def fn(r,s):
        A=r
        B=-s
        U,V=1.,-1.
        for i in range(-1,4):
            q,f=bump((r-i-.31)/.20)
            t,g=bump((s-i-.20-(eps if i%n==0 else 0))/.20)
            U-=.34*q
            V+=.62*t
            A-=.34*.20*f
            B+=.62*.20*g
        return U,V,A,B
    return fn

def partial(n):
    P=(.62-.34)*.20*(10/32)/2
    z0=state(0.,0.,clock(n,0))[3]
    # Choose the initial wall at sigma zero, then repeat with the same speed.
    z0=-z0
    def obs(t,eps):
        z=z0+t*P
        h,r,k,sig,psi=state(t,z,clock(n,eps))
        return np.array([z-sig,t-psi]),np.array([h-1+r,r+k])/2
    def diff(t):
        eps=1e-6
        return (obs(t,eps)[0]-obs(t,-eps)[0])/(2*eps)
    out=[]
    for i in range(3):
        t=i+.25
        response=diff(t)-diff(i)
        pred=obs(t,0.)[1] if i%n==0 else np.zeros(2)
        out.append([float(response[0]),float(max(abs(response+pred))),
                    float(max(abs(diff(i+1)-diff(i))))])
    return out

def axial():
    u,v=.64,-.83
    a,b=m.sqrt(1-u*u)/2,m.sqrt(1-v*v)/2
    H=2*m.pi/(a-b)
    P=H*(u+v)/2
    h=2/(u-v)
    p=h*(u+v)/2
    wz=h*(a-b)
    wt=a+b-p*(a-b)
    d=m.sqrt(1+wz*wz-wt*wt)
    q,j=wt/d,-wz/d
    return [abs(j*H-q*P+2*m.pi),abs(wt*H+wz*P-q*H/h)]

def compute_data():
    return dict(cuts=list(checks()),axial=axial(),one=partial(1),two=partial(2),through=partial(5))

replay_data = compute_data
