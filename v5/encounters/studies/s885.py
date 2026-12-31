from math import sqrt,pi
import json
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jet(h,q,x,y):
    # diagonal spatial rows, Pi=(q,0)
    v=(1+x)*q/h
    d=sqrt((1+x-v*v)*(1+y))
    l1=d/(1+x-v*v)
    l2=d/(1+y)
    T=l1*x+l2*y-3*d
    return [d+v*l1*v,l1*v,T]

def compute_data():
    a=.3
    x=2/sqrt(1-2*a*a)-1
    y=4/(1+x)-1-a*a
    data={'rank2':jet(2,a,x,y),'rank1':jet(2,1,1,0),
          'lower':jet(2,a,0,3-a*a)}
    for key,H in [('small',1.4),('large',3.2)]:
        Q=.2
        t=1/H
        A=max(t*t+(Q/H)**2,min(1,sqrt(3)*t))
        q=sqrt(H*H*A-1)
        w=(1+Q/q)/2
        T=jet(H,q,H*H/(1+q*q)-1,0)[2]
        data[key]=[w*q-(1-w)*q,T]
    u,v=.6,.8
    slope=3*v*(1+v)
    beta=-6*u+slope*u/v
    f=-3*u*u
    t=u/2
    H=1/t
    Q=(v+1)/2/t
    n=v/u
    hn=sqrt(1+n*n)
    T=-2*H+(2*n*n-1)/hn+2*(Q-n)**2/(H-hn)
    data['support']=[slope,beta,f-slope*v-beta*u,H,Q,T]
    d=.8
    H=1/d
    data['shift']=[H-c+c-d for c in (0.,1.,1.45)]
    R=1.35
    surface=4*pi*R**2*(1-d)*R
    trace=3+jet(H,.75,0.,0.)[2]
    data['wall']=[trace,trace-surface/(4*pi*R**3/3)]
    return data

replay_data = compute_data
