from copy import deepcopy
from math import pi, sqrt, exp
from pathlib import Path
import json
import numpy as np


grids = [(768,64),(1536,128)]
meshes = [(512,24),(1024,48)]
centers = [10,20,40]
radii = [16,32,64,128]
profiles = [0j,.5+.4j]
step = 1e-5


def require(cond, label):
    if not cond:
        raise ValueError(label)


def quad(N,na,b):
    angle = np.exp(2j*pi*np.arange(na)/na)
    t = np.linspace(-14.,14.,N+1)[:,None]
    u = np.exp(t)*angle
    w = np.exp(2*t)*(28/N)*(2*pi/na)
    w[[0,-1]] *= .5
    q = u*u-b
    s = abs(q)**2
    tail = 8*pi*exp(-28)
    price = np.sum(w*4*s/(1+s)**2)+tail
    area = np.sum(w*16*abs(u)**2/(1+s)**2)
    ell = sqrt(8*pi/price)
    # P=1, Q=u^2-b. Directions dP, dQ_0, dQ_1 in that order.
    result = []
    kernel = w*8*(s-1)*q.conj()/(1+s)**3
    for H,dq in [(q,0),(-1,0),(-u,1)]:
        moment = ell**3*np.sum(kernel*u.real*H)
        for coeff in [1,1j]:
            result.append(float(-4*pi*ell*dq*coeff.real-(coeff*moment).real))
    # Scaling the profile at fixed centre uses dQ=-2u^2 in unnormalised coordinates.
    dilation = -ell**2*(np.sum(kernel*(1+ell*u.real)*(2*u*u)).real+4*tail)
    return dict(N=N,na=na,profile=[b.real,b.imag],ell=ell,area=float(area),
                test=result,peak=max(map(abs,result)),shift=float(dilation))


def tail_test(n,B):
    x = np.linspace(1.,2.,2049)
    t = (x-1)*(2-x)
    chi = np.zeros_like(x)
    dc = chi.copy()
    i = t>0
    chi[i] = np.exp(4-1/t[i])
    dc[i] = chi[i]*(3-2*x[i])/t[i]**2/B
    r = B*x
    v = r**(-n)
    s,c = 2*v/(1+v*v),(1-v*v)/(1+v*v)
    th = -n*s/r
    d = 1+th*th
    pressure = 2*s*c*chi+s*s/d*(th*dc-n*n*s*c*chi/r**2)
    got = pi*np.trapezoid(r*(th*chi+r*pressure),r)
    leading = 4*pi*B**(3-n)*np.trapezoid(chi*x**(2-n),x)
    return dict(n=n,B=B,got=float(got),leading=float(leading),rel=float(abs(got/leading-1)))


def clock(N):
    h = 2*pi/N
    v = z = 0j
    def rhs(y):
        return 2+2j*y
    for _ in range(N):
        a = rhs(v)
        b = rhs(v+h*a/2)
        c = rhs(v+h*b/2)
        d = rhs(v+h*c)
        z += h*(v+h*(a+b+c)/6)
        v += h*(a+2*b+2*c+d)/6
    return dict(N=N,re=z.real,im=z.imag,err=max(abs(z-2j*pi),abs(v)))


def cluster(N,na,B):
    angle = np.exp(2j*pi*np.arange(na)/na)
    grid = np.linspace(0,1,N+1)[:,None]
    wt = np.ones_like(grid)
    wt[[0,-1]] = .5
    m = 3
    unit = 4*pi*m
    def moments(s,details=False):
        areas = np.zeros(3)
        variation = np.zeros(3)
        for loc,scale,mult in ((0,1.,1),(B,s,2)):
            width = 24+m*np.log((B/2)/scale)
            radius = scale*np.exp((grid*width-24)/m)
            dz = radius*angle
            z = loc+dz
            measure = mult*wt*(2*pi*width/(na*m*N))*radius**2
            z1 = dz if loc==B else z-B
            t0,t1,t2 = (1/z)**m,(s/z1)**m,(s/(z+B))**m
            F = t0+t1+t2
            dF = -m*(t0/z+t1/z1+t2/(z+B))
            f2 = abs(F)**2
            common = 4*measure/(1+f2)**2
            p,g = common*f2,common*abs(dF)**2
            u = (z*z).real/B**2
            areas += [p.sum(),(p*(u+4*(z.real/B)**2)).sum(),(g*u).sum()]
            if details:
                # The fixed-pole g moment on the full plane is exactly constant.
                h = m*(t1-t2)
                fac = -measure*z.real/(unit*B)
                variation[0] += np.sum(fac*8*(1-f2)*(F.conj()*h).real/(1+f2)**3)
                for j,sig in enumerate([1,-1],1):
                    f = abs(t0+exp(sig*m*step)*t1+exp(-sig*m*step)*t2)**2
                    variation[j] += np.sum(fac*4*f/(1+f)**2)
        ell2 = 3*unit/areas[0]
        return dict(B=B,N=N,na=na,s=s,ell=sqrt(ell2),
                    c2=float((ell2*areas[1]-areas[2])/(2*unit)),
                    response=float(ell2*variation[0]),
                    fd=float(ell2*(variation[1]-variation[2])/(2*step)))
    lo,hi = .2,.4
    left,right = moments(lo),moments(hi)
    require(left['c2']<0<right['c2'],'sign')
    for _ in range(32):
        mid = (lo+hi)/2
        if moments(mid)['c2']<0:
            lo = mid
        else:
            hi = mid
    return dict(moments((lo+hi)/2,True),left=left['c2'],right=right['c2'])


def compute():
    return dict(quad=[quad(N,na,b) for N,na in grids for b in profiles],
                tail=[tail_test(n,B) for n in range(2,6) for B in radii],
                clock=[clock(N) for N in (1024,2048)],
                cluster=[cluster(N,na,b) for N,na in meshes for b in centers])


def audit(data):
    q = data['quad']
    require([len(data[x]) for x in ('quad','tail','clock','cluster')]==[4,16,2,6],'inventory')
    err = max(max(abs(x['area']-8*pi),max(map(abs,x['test'])),x['peak']) for x in q)
    require(err<1e-7 and abs(q[2]['ell']-sqrt(8/pi))<1e-7 and
            max(abs(a['ell']-b['ell']) for a,b in zip(q[:2],q[2:]))<1e-7,'kernel')
    center = max(abs(x['shift']+16*pi) for x in q)
    require(center<1e-7,'center')
    errors = []
    for n in range(2,6):
        rows = [r for r in data['tail'] if r['n']==n]
        errors.append(abs(rows[-1]['got']/rows[-2]['got']/2**(3-n)-1))
        require(rows[-1]['rel']<.002 and errors[-1]<.01,'source')
    require(max(r['err'] for r in data['clock'])<1e-7,'clock')
    coarse,fine = data['cluster'][:3],data['cluster'][3:]
    fd = max(abs(r['response']-r['fd']) for r in coarse+fine)
    delta = max(abs(a[key]-b[key]) for a,b in zip(coarse,fine) for key in ('s','response'))
    require(fd<1e-6 and delta<1e-5 and abs(fine[-1]['s']-1/sqrt(13))<.03 and
            abs(fine[-1]['response']+.8)<.03 and max(abs(r['c2']) for r in coarse+fine)<1e-8,'poles')
    return dict(err=err,center=center,ratio=max(errors),fd=fd,delta=delta)


def mutations(data):
    for i in range(5):
        d = deepcopy(data)
        if i==0:
            d['quad'][0]['test'][0] = 1.
        elif i==1:
            d['quad'][0]['shift'] = 0.
        elif i==2:
            d['tail'][-1]['got'] *= 2.
        elif i==3:
            d['clock'][-1]['err'] = 1.
        else:
            d['cluster'][-1]['response'] *= -1.
        yield d
