from copy import deepcopy
from math import pi, sqrt, sin
from pathlib import Path
import json
import numpy as np


n, m = 12, 8
k = 1.
radii = [400,800,1600]
ratios = [.85,1.,1.15]
centers = [10,20,40]
grids = [32,64]
meshes = [(512,24),(1024,48)]


def require(test, name):
    if not test:
        raise ValueError(name)


def circle(N,ratio,sign):
    ell = ratio*sqrt(n**3*sin(pi/n)/pi)/k
    t = np.linspace(-24,24,48*N+1)[:,None]
    phi = np.arange(32)*2*pi/32
    r = ell*np.exp(t/n)
    x,y = r*np.cos(phi), r*np.sin(phi)
    u,v = x*x-y*y,2*x*y
    p = (k/np.cosh(t))**2
    g = (n/k)**2*p/r**2
    vol = r**2*(2*pi/(n*N))
    vol[[0,-1]] *= .5
    def integ(f):
        return float(np.sum(vol*f)/f.shape[1])
    val = integ(u*(p-g)+4*x*x*p)
    theory = 16*pi**2*k**2*ell**4/(n**2*sin(2*pi/n))
    slope = np.tanh(t)
    dp = -2*n*slope*x*p
    dg = (2-2*n*slope)*x*g
    phase = -integ(dp)/k
    shift = max(abs(integ(2*k*sign*slope*g*w)) for w in (v,-u))
    angular = integ(sign*n*p/k)
    pred = 4*pi*n
    tests = []
    for R in radii:
        J = 1+x/R
        a,b = 1+g+p,1+g+p/J**2
        h = np.sqrt(a*b)
        dH = J*((b*(dg+dp)+a*(dg+dp/J**2))/(2*h)-dp)
        d = R*integ(dH)
        tests.append(dict(R=R,d=d,error=abs(d-theory)/theory))
    return dict(N=N,ratio=ratio,sign=sign,val=val,theory=theory,tests=tests,
                phase=phase,shift=shift,flow=angular,expected=sign*n*pred*ratio**2/k,
                T=integ(p-g),target=pred*(ratio**2-1))


def cluster(N,na,b):
    angle = np.exp(2j*pi*np.arange(na)/na)
    grid = np.linspace(0,1,N+1)[:,None]
    wt = np.ones_like(grid)
    wt[[0,-1]] = .5
    unit = 4*pi*m
    def moments(s):
        areas = np.zeros(6)
        for loc,scale,mult in ((0,1.,1),(b,s,2)):
            width = 24+m*np.log((b/2)/scale)
            radius = scale*np.exp((grid*width-24)/m)
            dz = radius*angle
            z = loc+dz
            measure = wt*(2*pi*width/(na*m*N))*radius**2
            # Keep each pole displacement without subtraction of nearby numbers.
            z1 = dz if loc==b else z-b
            t0,t1,t2 = (1/z)**m,(s/z1)**m,(s/(z+b))**m
            F = t0+t1+t2
            dF = -m*(t0/z+t1/z1+t2/(z+b))
            common = 4*measure/(1+abs(F)**2)**2
            p,g = common*abs(F)**2,common*abs(dF)**2
            vals = [p.sum(),g.sum()]
            for l in (2,4):
                zz = (z/b)**(l-1)
                u = (zz*z/b).real
                vals.extend([(p*(u+2*l*(z.real/b)*zz.real)).sum(),(g*u).sum()])
            areas += mult*np.array(vals)
        ell2 = 3*unit/areas[0]
        return dict(b=b,N=N,na=na,s=s,ell=sqrt(ell2),
                    area=float(areas[1]/(3*unit)-1),
                    c2=float((ell2*areas[2]-areas[3])/(2*unit)),
                    c4=float((ell2*areas[4]-areas[5])/(2*unit)))
    lo,hi = .2,.4
    left,right = moments(lo),moments(hi)
    require(left['c2']<0<right['c2'],'bracket')
    for _ in range(32):
        mid = (lo+hi)/2
        if moments(mid)['c2']<0:
            lo = mid
        else:
            hi = mid
    return dict(moments((lo+hi)/2),left=left['c2'],right=right['c2'],
                maxarea=max(abs(left['area']),abs(right['area']),abs(moments(lo)['area'])))


def compute():
    return dict(circle=[circle(N,t,s) for N in grids for t in ratios for s in (-1,1)],
                cluster=[cluster(N,na,b) for N,na in meshes for b in centers])


def audit(data):
    rows = data['circle']
    require(len(rows)==12 and len(data['cluster'])==6,'count')
    err = max(abs(r[x]-r[y])/(1+abs(r[y])) for r in rows
              for x,y in [('val','theory'),('flow','expected'),('T','target')])
    require(err<1e-8,'direction')
    gauge = max(max(abs(r['phase']),r['shift']) for r in rows)
    require(gauge<1e-8,'phase')
    quot = [r['tests'][-2]['error']/r['tests'][-1]['error'] for r in rows]
    bend = max(r['tests'][-1]['error'] for r in rows)
    require(3.8<min(quot)<=max(quot)<4.2 and bend<.002,'curvature')
    coarse,fine = data['cluster'][:3],data['cluster'][3:]
    root = 1/sqrt(13)
    for r in coarse+fine:
        require(r['left']<0<r['right'] and abs(r['c2'])<1e-8 and
                max(abs(r['area']),r['maxarea'])<1e-6,'root')
        if r['b']==40:
            require(abs(r['s']-root)<.02,'root')
            require(abs(r['c4']-.8)<.02,'fourth')
    step=max(abs(r[key]-s[key]) for r,s in zip(coarse,fine) for key in ('s','c4'))
    require(step<1e-5,'step')
    return dict(err=err,gauge=gauge,lo=min(quot),hi=max(quot),bend=bend,step=step)


def mutations(data):
    for i in range(5):
        d = deepcopy(data)
        r = d['circle'][0]
        a = d['cluster'][-1]
        if i==0:
            r['flow'] *= -1
        elif i==1:
            r['phase'] += 1
        elif i==2:
            r['tests'][-1]['error'] = 1.
        elif i==3:
            a['s'] *= 2
        else:
            a['c4'] = 0.
        yield d
