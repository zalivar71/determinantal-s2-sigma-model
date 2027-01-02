from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def compute_data():
    x,w=np.polynomial.legendre.leggauss(112)
    h=np.exp(1-1/(1-x*x))
    f=x*h
    d=h*(1-2*x*x/(1-x*x)**2)
    F,dF=f[:,None],d[:,None]
    u=-3.+x[:,None]
    G,dG=f[None,:],d[None,:]/.4
    measure=.4*m.pi*w[:,None]*w[None,:]
    rows=[]
    for center in (5.5,6.6,7.7):
        r=(center+.4*x[None,:]-u)/2
        B=np.sum(measure*F**2*G**2*(1/r**5+3/r**7))
        A=np.sum(4*measure*G*(2*F**3/r**7-2*F*dF**2/r**5))
        C=np.sum(4*measure*F*(2*G**3/r**7-2*G*dG**2/r**5))
        rows.append([A,B,C])
    a,b,c=np.array(rows).T
    # The metric on these three test functions is diagonal because supports are disjoint.
    i=np.cross(a,[0,0,1.])
    i/=np.linalg.norm(i)
    j=np.cross(a,i)
    j/=np.linalg.norm(j)
    def vector(t):
        return i*m.cos(t)+j*m.sin(t)
    lo,hi=0.,m.pi
    init=c @ vector(lo)**3
    for _ in range(55):
        t=(lo+hi)/2
        if init*(c @ vector(t)**3)>0:
            lo=t
        else:
            hi=t
    y=vector((lo+hi)/2)
    def bound(r):
        return m.pi*.4*(w @ f**2)**2*(1/r**5+3/r**7)
    return dict(first=rows[0],second=rows[1],third=rows[2],
                chosen=y.tolist(),outcome=[a @ y,b @ y**2,c @ y**3],
                bounds=[bound(6.1),bound(3.5)])

replay_data = compute_data
