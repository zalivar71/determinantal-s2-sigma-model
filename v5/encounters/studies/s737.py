from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

pi=np.pi
B=7*pi/8
W=32.
def bump(x):
    return np.exp(1-1/np.maximum((1-x)*(1+x),1.e-10))
def step(t):
    x=np.exp(-1/np.maximum(t,1e-10))
    return x/(x+np.exp(-1/np.maximum(1-t,1e-10)))
def j(s):
    return pi/2*np.sin(pi*s)*step(20*(1-s))

def sample(n):
    nodes,weights=roots_legendre(n)
    def grid(a,b):
        return a+(b-a)*((nodes+1)/2),weights*((b-a)/2)
    def tail(x,power):
        x=np.clip(np.asarray(x),.95,1.)
        s=x[...,None]+(1-x[...,None])*(nodes+1)/2
        return (1-x)/2*(j(s)**power @ weights)
    def main(s):
        return pi*pi/8*(s-np.sin(2*pi*s)/(2*pi))
    J=(1-np.cos(.95*pi))/2+tail(.95,1)
    K=(main(.95)+tail(.95,2))/J**2
    total=2*K*(B/W)**2
    tm=total/2
    def f(t):
        s=np.abs(t)
        return np.where(s<=.95,1-(1-np.cos(pi*s))/(2*J),tail(s,1)/J)
    def df(t):
        return -np.sign(t)*j(np.abs(t))/J
    def ddf(s):
        return -pi*pi*np.cos(pi*s)/(2*J)
    def P(s,L):
        x=np.abs(s)
        a=np.where(x<=.95,main(x)/J**2,K-tail(x,2)/J**2)
        return (L/W)**2*(K+np.sign(s)*a)
    def args(T,X,L):
        a=T-X
        b=T+X
        for _ in range(10):
            a,b=T-X-P(b,L),T+X-P(a,L)
        return a,b
    def angle(T,X,Y,Z,sig,B0=B):
        L=B0*bump(Y)*bump(Z)
        a,b=args(T,X,L)
        return L*(f(a)+sig*f(b))
    def event(sig,a,b):
        t=(a+b+P(a,B)+P(b,B))/2
        x=(b-a+P(a,B)-P(b,B))/2
        p=(B*df(a)/W)**2
        thL=f(a)+sig*f(b)-2*df(a)*(P(a,B)+P(b,B))/(1+p)
        theory=[2*B*df(a)/(1+p),B*(ddf(a)+sig*ddf(b))/(1-p*p),-2*B*thL]
        h=1e-4
        def value(t0,x0,y0=0): return angle(t0,x0,y0,0.,sig)
        centre=value(t,x)
        obs=[(value(t+h,x)-value(t-h,x))/(2*h),
             (value(t,x+h)+value(t,x-h)-2*centre)/h**2,
             (value(t,x,h)+value(t,x,-h)-2*centre)/h**2]
        return dict(t=t,x=x,theta=centre,formula=theory,finite=obs)
    r1,r2,r3=np.arccos([1-10*J/7,1-2*J/7,4*J/7])/pi
    events=[event(1,s,s) for s in [-r1,-r2,r2,r1]]
    for s in [1,-1]:
        a,b=r3*s,(r3-1)*s
        events.extend([event(-1,a,b),event(-1,b,a)])
    def loop(T,X,sig,size,B0=B):
        v=np.arange(size)/size
        o=np.ones(size)
        y=np.r_[v,o,1-v,0*o]
        z=np.r_[-o,2*v-1,o,1-2*v]
        th=angle(T,X,y,z,sig,B0)
        field=np.cos(th)+1j*np.sin(th)*np.sin(z)
        def advance(a): return np.angle(np.roll(a,-1)*np.conj(a))
        phase=advance(field)
        return dict(turn=phase.sum()/(2*pi),reverse=advance(field[::-1]).sum()/(2*pi),
                    gap=np.min(abs(field)),step=np.max(abs(phase)))
    loops=[]
    for size in (128,256):
        reduced=3*pi/8
        loops.append(dict(size=size,aligned=loop(tm,0,1,size),
                          opposite=loop(tm,0,-1,size),
                          reduced=loop(tm*(reduced/B)**2,0,1,size,reduced),
                          incoming=[loop(-2,x,-1,size) for x in (-2,2)],
                          outgoing=[loop(2,x,-1,size) for x in (total-2,2-total)]))
    # (7) for Y=Z=0. Split off the two rounded ends in the spatial integral.
    H=1+tm-total
    cut=(.95-P(.95,B)+tm)
    # At T_m the two characteristic arguments in the central column satisfy b=-a.
    X,weight=np.concatenate([np.array(grid(l,h)) for l,h in
                             [(-H,-cut),(-cut,0.),(0.,cut),(cut,H)]],axis=1)
    a,b=args(tm,X,B)
    u,v=B*df(a)/W,B*df(b)/W
    p,r=u*u,v*v
    e=(p+r+2*p*r)/(1-p*r)
    current=(p-r)/(1-p*r)
    integrals=[]
    err=0.
    pressure=[]
    for sign in [1,-1]:
        dt=(u+sign*v)/(1+sign*u*v)
        dx=(sign*v-u)/(1+sign*u*v)
        d=np.sqrt(1+dx**2-dt**2)
        energy=(1+dx*dx)/d-1
        err=max(err,np.max(abs(energy-e)),np.max(abs(-dx*dt/d-current)))
        pressure.append(1-d)
        integrals.append(W*float(weight @ energy))
    s=np.linspace(-.9,.9,45)
    a,b=args(-.31,s,B)
    flow=[]
    for sign in [1,-1]:
        u,v=B*df(a)/W,sign*B*df(b)/W
        dt=(u+v)/(1+u*v)
        dx=(v-u)/(1+u*v)
        flow.append(-dt*dx/np.sqrt(1+dx**2-dt**2))
    return dict(n=n,J=J,total=total,tm=tm,events=events,loops=loops,integrals=integrals,
                expected=2*W*total,error=err,pressure=np.max(abs(pressure[0]-pressure[1])),
                flow=np.max(abs(flow[0])),flow_error=np.max(abs(flow[0]-flow[1])),
                gap=1.5-1-total)

def compute():
    return [sample(n) for n in (32,56,88)]
