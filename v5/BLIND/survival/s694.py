from pathlib import Path
import math
import json
import numpy as np

p = Path(__file__).resolve().parents[1]
pi = math.pi
e = np.array([1.,0.,0.])


def encode(data):
    return json.dumps(data, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n'


def integral(n):
    z,w = np.polynomial.legendre.leggauss(n)
    d = (1-z*z)*(2*pi*z-np.sin(2*pi*z))/z**2
    f = 4*(1-z*z)*(pi*np.sinc(z))**2
    j = -pi*(w@(z*f*d))/2
    d1 = 2*pi*(w@(z*d))
    k = d1+32*pi**2/3
    return dict(n=n, D1=float(d1), K=float(k), J=float(j),
                U=float(j-2*pi**2*(w@(f*(1-z*z)))), slope=float(k+j),
                equator=4*pi+4*pi**3/3, half=0.)


def dot(a,b):
    return (a*b).sum(axis=-1)


def simpson(n):
    w = np.ones(n+1)
    w[1:-1:2] = 4
    w[2:-1:2] = 2
    return w/(3*n)


def path(n, mu, k):
    # The meridian extends periodically in polar angle, including negative sine.
    alpha = np.arange(2*n)*pi/n
    z = np.cos(alpha)
    a = np.sin(alpha)
    theta = np.linspace(0, 2*pi, n+1)[:,None]
    axis = np.stack([z,a,0*z],axis=-1)
    ct,st = np.cos(theta)[...,None],np.sin(theta)[...,None]
    f = e*ct+np.cross(axis,e)*st+axis*z[:,None]*(1-ct)
    tan = np.array([0.,0.,-1.])*ct+np.cross(axis,[0.,0.,-1.])*st
    x = theta*z
    zz = (a*theta)[...,None]*((x/2*np.sinc(x/(2*pi))**2)[...,None]*tan+
                                np.sinc(x/pi)[...,None]*np.cross(f,tan))
    m = f+mu*zz
    m /= np.sqrt(dot(m,m))[...,None]
    u = np.zeros_like(m)
    for i in range(1,len(m)):
        lo,hi = m[i-1],m[i]
        co = dot(lo,hi)
        t = lo-co[:,None]*hi
        sn = np.sqrt(dot(t,t))
        scale = np.divide(np.arctan2(sn,co),sn,out=np.ones_like(sn),where=sn>1e-14)
        u[i] = u[i-1]-(dot(u[i-1],hi)/(1+co))[:,None]*(lo+hi)+scale[:,None]*t

    def polar(y):
        return (np.roll(y,-1,axis=1)-np.roll(y,1,axis=1))/(2*pi/n)

    def along(y):
        return np.gradient(y,2*pi/n,axis=0,edge_order=2)

    ax = a.copy()
    ax[[0,n]] = 1.
    ma = polar(m)
    mp = along(m)
    az = k*np.cross(e,m)
    lap = (np.roll(m,-1,axis=1)+np.roll(m,1,axis=1)-2*m)/(pi/n)**2
    lap += (z/ax)[:,None]*ma+k*np.cross(e,az)/ax[:,None]**2
    # Values at the poles have zero integration weight.
    w = simpson(n)*2*pi
    area = 2*pi*pi*simpson(n)*a[:n+1]
    area[[0,-1]] = 0.

    def avg(y):
        return float(area @ y[:n+1])

    b = -a*(w @ dot(mp,ma))
    bs = -a*(w@(dot(along(u),ma)+dot(mp,polar(u))))
    hp = w @ dot(mp,u+lap)
    sq = dot(u[-1],u[-1])
    ang = dot(ma[-1],ma[-1])+dot(az[-1],az[-1])/ax**2
    flux = z*(sq-ang)/2-a*dot(u[-1],ma[-1])
    edge = avg(z*(sq+ang)/2)
    return dict(U_side=avg(flux), U_bulk=avg(z*hp-b-bs),
                J=edge, K=avg(b), equator=float(b[n//2]), half=float(b[n//3]/a[n//3]**2),
                twist=float(dot(u[-1],az[-1])[n//2]))


def test(n,k):
    dh = .0001
    pos,neg,base = [path(n,t,k) for t in (dh,-dh,0.)]
    deriv = {name:(pos[name]-neg[name])/(2*dh) for name in pos}
    # The z projection of grad z is sin(alpha)**2.
    # K = change in B integrated over the sphere, less the radial dipole.
    deriv['K'] -= integral(64)['D1']
    deriv['slope'] = deriv['K']+deriv['J']
    return dict(n=n,k=k,zero=max(abs(base[r]) for r in ('U_side','J')),
                plus=pos,minus=neg,change=deriv)


def instrument():
    z,w = np.polynomial.legendre.leggauss(32)
    d = .013
    r = 1.17
    ell = d*z+np.sqrt(r*r-d*d*(1-z*z))
    fit = float(1.5*(w@(z*ell)))
    weights = (1-z*z)*(1+d*z)
    return dict(d=d, fit=fit, fixed=float(1.5*(w@(z*r))),
                centroid=float(r*(w@(z*weights))/(w @ weights)), predicted=r*d/5)


def compute():
    return dict(theory=[integral(n) for n in (64,128)],
                paths=[test(n,1) for n in (48,96,192)]+[test(96,-1)], instrument=instrument())
