from copy import deepcopy
from functools import lru_cache
from math import pi
import numpy as np


@lru_cache(None)
def mesh(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return (x+1)/2,w/2


SIZES=np.sqrt(np.array([1.,2.,3.]))
POLES=np.array([1.,8.,27.])


def step(t):
    z=1/t-1/(1-t)
    a=np.exp(-np.abs(z))
    return np.where(z>0,a/(1+a),1/(1+a)),a/(1+a)**2*(1/t**2+1/(1-t)**2)


def budgets(n,m):
    q,w=mesh(n)
    rho=q/(1-q)
    k=2*pi*rho*w/(1-q)**2
    lift,dstep=step(q)
    def radial(s):
        return 1/(1+(rho/s)**6)
    def inertia(s):
        u=radial(s)
        return np.sum(4*u*(1-u)*k,axis=-1)
    def sin2(s):
        return 32*s**6/(8+s**6)**2
    c=inertia(1.)
    Q,H,price,scale,delay=0.,0.,0.,0.,0.
    init=radial(1.)
    def deriv(h):
        return -6*h*(1-h)/(q*(1-q))
    for j,s,b in zip(m,SIZES,np.roll(SIZES,-1)):
        f=radial(s)
        H-=3*j*np.sum(w*(deriv(f)*init+f*deriv(init)))
        Q+=j*inertia(s)
        angle=2*pi*j*dstep
        dsize=(b-s)*dstep
        size=s+(b-s)*lift
        price+=np.sum(w*(inertia(s)*angle**2+
                         inertia(size[:,None])*9*(dsize/size)**2))
        scale+=c*np.sum(w*(s**2*angle**2+9*dsize**2))
        delay+=np.sum(w*(sin2(s)*angle**2+sin2(size)*9*(dsize/size)**2))
    return dict(n=n,H=H,Q=Q,price=price,scale=scale,delay=delay)


def cartesian(n,m):
    t=np.arange(1,n,dtype=float)/n
    h=np.r_[0.,step(t)[0],1.]
    vectors=[]
    for j,s,b in zip(m,SIZES,np.roll(SIZES,-1)):
        for size,ang in [(s+0*h,2*pi*j*h),(s+(b-s)*h,0*h)]:
            beta=2*np.arctan(size**3/np.sqrt(8.))
            vectors.append(np.stack((np.sin(beta)*np.cos(ang),np.sin(beta)*np.sin(ang),
                                     np.cos(beta)),axis=1))
    v=np.concatenate(vectors)
    e0=np.array([v[0,2],0.,-v[0,0]])
    # Minimal rotation along each short spherical arc.
    a,b,c=e0
    sums=v[1:]+v[:-1]
    den=1.+np.sum(v[:-1]*v[1:],axis=1)
    for (x,y,z),(sx,sy,sz),d in zip(v[1:],sums,den):
        g=(a*x+b*y+c*z)/d
        a-=g*sx
        b-=g*sy
        c-=g*sz
    out=np.array([a,b,c])
    return dict(n=n,re=out@e0,im=v[0]@np.cross(e0,out),
                norm=np.linalg.norm(out),normal=out@v[0])


def profile(m):
    x=np.unique(np.r_[np.exp(np.linspace(-16.,16.,2049)),POLES])[::-1]
    M=2*POLES/(x[:,None]+POLES)
    p=M@m
    z=np.exp(2j*pi*p)
    unwrapped=np.unwrap(np.angle(z))/(2*pi)
    idx=[np.flatnonzero(x==a)[0] for a in POLES]
    weights=np.linalg.solve(M[idx],unwrapped[idx])
    return dict(step=np.max(abs(np.diff(p))),turns=unwrapped[-1]-unwrapped[0],
                weights=weights.tolist(),cond=np.linalg.cond(M[idx]),
                re=z[idx[1]].real,im=z[idx[1]].imag)


def compute():
    cases=[]
    for name,m in [('zero',[1,-2,1]),('whole',[6,-3,0])]:
        for sign in [1,-1]:
            v=np.array(m)*sign
            cases.append(dict(name=name,sign=sign,m=v.tolist(),profile=profile(v),
                              costs=[budgets(n,v) for n in (64,128,256)],
                              arrows=[cartesian(n,v) for n in (512,1024,2048,4096)]))
    return dict(cases=cases)


def need(test,label):
    if not test:
        raise ValueError(label)


def point(r):
    return complex(r['re'],r['im'])


def estimate(c):
    return (4*point(c['arrows'][-1])-point(c['arrows'][-2]))/3


def audit(d):
    cases=d['cases']
    need(len(cases)==4,'count')
    err,raw,ext,inv=0.,0.,0.,0.
    for c in cases:
        total=sum(c['m'])
        p=c['profile']
        need(p['step']<.4 and abs(p['turns']-2*total)<1e-4,'unwrapping')
        inv=max(inv,max(abs(np.array(p['weights'])-c['m'])))
        need(inv<1e-9,('weights',inv))
        for r in c['costs'][1:]:
            err=max(err,abs(r['H']-3*total),abs(r['Q']))
            need(err<2e-9 and abs(r['price']/r['scale']-1)<2e-9,('integral',r))
        need(abs(c['costs'][1]['price']/c['costs'][2]['price']-1)<2e-9,'grid')
        z=point(p)
        e1,e2=[abs(point(r)-z) for r in c['arrows'][-2:]]
        raw=max(raw,e2)
        ext=max(ext,abs(estimate(c)-z))
        need(raw<.003 and ext<2e-5 and (e2<=1e-9 or 3.5<e1/e2<4.5),
             ('arrow',c['name'],raw,ext,e1/e2))
    for a,b in zip(cases[::2],cases[1::2]):
        for x,y in zip(a['costs'],b['costs']):
            need(abs(x['price']/y['price']-1)<2e-9 and
                 abs(x['delay']-y['delay'])<2e-10,'pair')
        need(abs(point(a['profile'])*point(b['profile'])-1)<1e-12,'cancel')
    sep=abs(estimate(cases[0])-estimate(cases[1]))
    need(sep>1.95 and abs(point(cases[0]['profile'])-np.exp(-2j*pi*74/315))<1e-12,'prediction')
    return dict(integrals=err,raw=raw,extrapolated=ext,inversion=inv,separation=sep)


def mutations(d):
    for key in ('H','Q','arrow','weight'):
        dd=deepcopy(d)
        c=dd['cases'][0]
        if key=='arrow':
            c['arrows'][-1]['im']*=-1
        elif key=='weight':
            c['profile']['weights'][1]+=.5
        else:
            c['costs'][-1][key]+=1
        yield dd
