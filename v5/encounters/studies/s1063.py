from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def probe(n):
    z,w=leggauss(n)
    r=(1+z)/2
    w=2*math.pi*w*r*r
    h=np.exp(-2*r*r/(1-r*r))
    A=float(w @ h)
    D=float(w @ (h*h))/4
    def F(x):
        return float(2*w @ (h*x/(1+np.sqrt(1+h*x))))
    def E(q):
        return F(q.real**2)+F(q.imag**2)
    beta=math.pi/9
    a=complex(math.cos(beta),math.sin(beta))
    b=a*1j
    k=D*math.sin(4*beta)
    def R(q,d,shared=False):
        if shared:
            def g(t):
                return (2*(q*d.conjugate()).real+t)*float(w @ (h/(np.sqrt(1+h*abs(q)**2)+np.sqrt(1+h*abs(q+t*d)**2))))
        else:
            u,v=q.real,q.imag
            c,s=d.real,d.imag
            m=np.sqrt(1+h*u*u)
            l=np.sqrt(1+h*v*v)
            def g(t):
                return float(w @ (h*(c*(2*u+t*c)/(m+np.sqrt(1+h*(u+t*c)**2))
                                   +s*(2*v+t*s)/(l+np.sqrt(1+h*(v+t*s)**2)))))
        lo,hi=-4*abs(q),4*abs(q)
        if not g(lo)<0<g(hi):
            raise ValueError('bracket')
        for _ in range(55):
            mid=(lo+hi)/2
            if g(mid)>0:
                hi=mid
            else:
                lo=mid
        return q+d*((lo+hi)/2)
    def T(q,x=a,y=b,shared=False):
        for d in (x,y,x,y):
            q=R(q,d,shared)
        return q
    out={}
    q0=1.5+0j
    e=E(q0)
    q=q0
    err=inv=raw=0.
    frac=[]
    for j in range(1,17):
        inv=max(inv,abs(R(R(q,a),a)-q),abs(R(R(q,b),b)-q))
        q=T(q)
        err=max(err,abs(E(q)-e))
        direct=float(2*w @ (np.sqrt(1+h*q.real**2)+np.sqrt(1+h*q.imag**2)-2))
        raw=max(raw,abs(direct-e))
        frac.append(F(q.imag**2)/e)
    out['balance']=[err,inv,raw,abs(T(T(q0),b,a)-q0)]
    angle=math.pi/4-beta
    lo,hi=0.,abs(q0)**2
    for _ in range(55):
        zz=(lo+hi)/2
        if F(zz*math.cos(angle)**2)+F(zz*math.sin(angle)**2)>e:
            hi=zz
        else:
            lo=zz
    out['fraction']=[frac[0],frac[-1],F(hi*math.sin(angle)**2)/e,
                     min(j-i for i,j in zip(frac,frac[1:]))]
    l=T(q0)
    m=T(q0,b,a)
    out['order']=[l.imag,m.imag,l.real*l.imag/math.sqrt((1+l.real**2)*(1+l.imag**2)),
                  m.real*m.imag/math.sqrt((1+m.real**2)*(1+m.imag**2))]
    d=(1+1j)/math.sqrt(2)
    out['null']=[abs(T(q0,1,1j)-q0),abs(T(q0,d,d*1j)-q0),
                 abs(T(q0,shared=True)-q0),max(abs(T(q)-q) for q in (a*d,a*d.conjugate()))]
    out['small']=[]
    out['scale']=[]
    for j in (4,16,64):
        t=1/math.sqrt(j)
        u=T(complex(t))
        v=-2*k/A*math.cos(2*beta)*t**3
        out['small'].extend([abs(u.imag/v-1),abs(F(u.imag**2)/(A*v*v)-1)])
        q=complex(t)
        for _ in range(j):
            q=T(q)
        theta=math.atan2(q.imag,q.real)-beta
        out['scale'].append(abs(math.tan(theta+math.pi/4)-math.tan(angle)*math.exp(-4*k/A)))
    return out

def compute_data():
    lo=probe(64)
    hi=probe(96)
    hi['refine']=[max(abs(u-v) for key in hi for u,v in zip(hi[key],lo[key]))]
    return hi

replay_data = compute_data
