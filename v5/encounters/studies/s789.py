"""Rank-one data and the scaled normal variational equation, one CPU."""
import json
from itertools import product
from pathlib import Path
import numpy as np

p=Path(__file__).resolve().parents[1]

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def rank():
    rows=[]
    for gamma,v in product((.1,.75,2.),(.1,.5,.9)):
        bound=np.sqrt((1-v*v)*(1+gamma**2))
        G=np.array([[0.,0.,gamma],[0.,0.,0.]])
        for frac in (0.,-.5,.5,1.1):
            speed=np.array([frac*bound,v])
            J=np.column_stack([speed,G])
            g=np.diag([-1.,1.,1.,1.])+J.T @ J
            d2=-np.linalg.det(g)
            row=dict(gamma=gamma,v=v,p=speed[0],frac=frac,d2=d2)
            if d2>0:
                d=np.sqrt(d2)
                pi=np.linalg.solve(np.eye(2)+G @ G.T-np.outer(speed,speed),speed)*d
                row.update(e=d+speed @ pi-1,S=(-G.T @ pi).tolist(),g00=np.linalg.inv(g)[0,0])
            rows.append(row)
    return rows

def step(t):
    x=np.clip(t,0.,1.)
    def kernel(u):
        return np.exp(-1/np.maximum(u,1.e-6))
    return kernel(x)/(kernel(x)+kernel(1-x))

def profiles(x):
    v=np.abs(x)
    a=1-v*v
    b=a*(1-step((v-2)*2)*v*v/9)
    c=-1+(b+1)*step((v-1)*2)
    d=step((v-.2)/.7)*(1-step(v-2.2))
    return np.array([a,b,c,d])*(1-step((v-4.1)/.8))

def simulate(n):
    speed=1/np.sqrt(1+.75**2)
    z=np.arange(-6*n,6*n+1)/n
    s=np.arange(8*n+1)/(2*n)
    start=profiles(z/speed)
    out=np.empty((4,len(s)))
    old=start
    out[:,0]=old[:,6*n]
    ratio=(speed/2)**2
    def lap(u):
        return u[:,:-2]+u[:,2:]-2*u[:,1:-1]
    now=np.zeros_like(old)
    now[:,1:-1]=old[:,1:-1]+.5*ratio*lap(old)
    out[:,1]=now[:,6*n]
    for j in range(2,len(s)):
        new=np.zeros_like(now)
        new[:,1:-1]=2*now[:,1:-1]-old[:,1:-1]+ratio*lap(now)
        old,now=now,new
        out[:,j]=now[:,6*n]
    exact=(profiles(s)+profiles(-s))/2
    # Compare against a separately sampled time derivative of the translated data.
    h=1.e-6
    derivative=(profiles(s+h)-profiles(s-h))/(2*h)
    der=np.gradient(out,1/(2*n),axis=1,edge_order=2)
    cases=[]
    for i in range(4):
        y=out[i]
        loc=np.flatnonzero((y[1:]>0)!=(y[:-1]>0)) if i<3 else []
        roots=[s[k]-y[k]*(s[k+1]-s[k])/(y[k+1]-y[k]) for k in loc]
        slopes=[der[i,k] for k in loc]
        cases.append(dict(roots=roots,slopes=slopes,err=float(max(abs(y-exact[i]))),
                          dx=float(max(abs(der[i]-derivative[i]))),
                          plateau=float(min(y[2*n:4*n+1])),last=y[-1]))
    return dict(n=n,cases=cases,early=float(max(abs(out[0,:int(2*n*1.2)+1]-out[1,:int(2*n*1.2)+1]))))

def compute():
    return dict(rank=rank(),wave=[simulate(n) for n in (64,128,256)])
