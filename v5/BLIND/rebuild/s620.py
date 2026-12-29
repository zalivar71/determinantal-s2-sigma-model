from copy import deepcopy
import numpy as np
from math import pi
from functools import lru_cache


@lru_cache(None)
def rule(n):
    return np.polynomial.legendre.leggauss(n)


def mesh(n, a, b):
    x, w = rule(n)
    return (a+b)/2 + x*((b-a)/2), w*((b-a)/2)


def bump(x, center, width):
    y = (x-center)/width
    d = 1-y*y
    if np.min(d) <= 0:
        raise ValueError("outside profile")
    b = np.exp(1-1/d)
    g = -2*y/d**2
    return b, b*g/width, b*(g*g-2/d**2-8*y*y/d**3)/width**2


def echo(n, T, j):
    s, ws = mesh(n, -.6, -.2)
    a, b, c = bump(s, -.4, .2)
    r = (T-s)/2
    m, shift, direct = 0., 0., 0.
    for center, scale in [(2.5, .02), (T-2.5, .02*j)]:
        u, w = mesh(n, center-.5, center+.5)
        F, f, df = bump(u, center, .5)
        m -= scale*np.sum(w*F)
        shift += .5*scale**2*np.sum(w*f*f)
        v = (T-r[:, None]-u[None, :])/r[:, None]
        h = a/r
        hr = -b/r-a/r**2
        ht = b/r
        hrr = c/r+2*b/r**2+2*a/r**3
        htr = -c/r-b/r**2
        hv = (ht[:, None]+v*hr[:, None])/2
        hvv = ((c/r)[:, None]+2*v*htr[:, None]+v*v*hrr[:, None]
               +(1-v*v)*(hr/r)[:, None])/4
        direct += scale*np.sum(ws[:, None]*(w*df)[None, :]*(hv**2+2*h[:, None]*hvv))
    reduced = m/2*np.sum(ws*(b*b/r**4-2*a*a/r**6))
    return dict(n=n, T=T, j=j, shift=shift, direct=direct, reduced=reduced)


def pair(n, radius, speed):
    r, w = mesh(n, .2, .6)
    a, b, _ = bump(-r, -.4, .2)
    init = 4*pi*np.sum(w*r**2*(b/r*(-a)-(a-r*b)/r*(a/r)))
    ref = 4*pi*np.sum(w*a*a)
    t, wt = mesh(n, (radius-.6)/(1-speed), (radius-.2)/(1-speed))
    R = radius+speed*t
    s = t-R
    A, dA, _ = bump(s, -.4, .2)
    B, dB = s*A, A+s*dA
    raw = 4*pi*np.sum(wt*R**2*((-dA/R-A/R**2)*B/R-(-dB/R-B/R**2)*A/R))
    conv = 4*pi*speed*np.sum(wt*R**2*(dA/R*B/R-dB/R*A/R))
    return dict(n=n, radius=radius, speed=speed, init=init, ref=ref, raw=raw, flux=raw+conv)


def charges(n):
    r, w = mesh(n, .2, .6)
    A, dA, _ = bump(-r, -.4, .2)
    U, Ur, V = A/r, -dA/r-A/r**2, dA/r
    k, l = .2, .1
    rp = 2*pi*k*np.sum(w*r*r*U*U)
    rj = 16*pi*k*l/15*np.sum(w*r**6*U*U)
    mu, wt = rule(12)
    ph = np.arange(24)*(2*pi/24)
    ux = (np.sqrt(1-mu**2)[:, None]*np.cos(ph)).reshape(1,-1)
    uy = (np.sqrt(1-mu**2)[:, None]*np.sin(ph)).reshape(1,-1)
    x, y = r[:, None]*ux, r[:, None]*uy
    weights = (w*r*r)[:, None]*np.repeat(wt,24)[None, :]*(2*pi/24)
    U, Ur, V = [q[:, None] for q in (U, Ur, V)]
    for mode in ('P', 'J'):
        m = l if mode=='J' else 0.
        G = 1+m*(x*x-y*y)
        gx, gy = G*Ur*ux+2*m*x*U, G*Ur*uy-2*m*y*U
        for sign in (-1, 1):
            p = V+sign*k*y*U*(x if mode=='J' else 1)
            sx, sy = -p*gx, -p*gy
            yield dict(n=n, mode=mode, sign=sign, py=np.sum(weights*sy),
                       jz=np.sum(weights*(x*sy-y*sx)),
                       p_ref=sign*rp if mode=='P' else 0.,
                       j_ref=sign*rj if mode=='J' else 0.)


def algebra():
    def om(a, b):
        return np.sum(a[1]*b[0]-a[0]*b[1])
    rng = np.random.default_rng(620)
    for i in range(3):
        a,b,z,q,r,s = rng.standard_normal((6,2,11))
        r *= .01*i
        s *= .02*i
        flux = om(a-z+r,b-q+s)-om(a,b)
        main = om(b,z)-om(a,q)+om(z,q)
        error = om(a-z,s)+om(r,b-q)+om(r,s)
        norm = np.linalg.norm
        bound = norm(a-z)*norm(s)+norm(b-q)*norm(r)+norm(r)*norm(s)
        yield dict(i=i,flux=flux,main=main,error=error,bound=bound,zz=om(z,q))


def compute():
    ns = [64,128,256]
    return dict(echo=[echo(n,T,j) for n in ns for T in (24,48) for j in (1,0,-1)],
                pair=[pair(n,r,v) for n in ns for r,v in ((.75,0.),(.8,0.),(.9,0.),(.75,.1))],
                charges=[row for n in ns for row in charges(n)], algebra=list(algebra()))


def need(test, key):
    if not test:
        raise ValueError(key)


def audit(d):
    errs = dict(echo=0., pair=0., charges=0., algebra=0.)
    def check(name,val,tol):
        need(abs(val)<tol,(name,val))
        errs[name] = max(errs[name],float(abs(val)))
    for key, count in zip(['echo','pair','charges','algebra'], [18,12,12,3]):
        need(len(d[key])==count, key)
    for n in (128,256):
        for T in (24,48):
            e = [r for r in d['echo'] if r['n']==n and r['T']==T]
            scale = e[1]['reduced']
            need(scale<0 and e[0]['direct']<0, 'echo sign')
            for r in e:
                need(0<r['shift']<.1,'shift')
                check('echo',(r['direct']-r['reduced'])/scale,2e-6)
                check('echo',r['direct']/scale-(1+r['j']),2e-6)
        a,b = [r['direct'] for r in d['echo'] if r['n']==n and r['j']==1]
        need(12<a/b<18,'time')
    for r in d['pair'][4:]:
        need(r['init']<-.1 and r['flux']>.1,'orientation')
        check('pair',r['init']+r['ref'],2e-9)
        check('pair',r['flux']-r['ref'],2e-9)
        if r['speed']:
            need(abs(r['raw']/r['ref']-1)>.01, 'moving control')
    for r in d['charges'][4:]:
        check('charges',r['py']-r['p_ref'],2e-10)
        check('charges',r['jz']-r['j_ref'],2e-10)
    for key,cols,tol in [('echo',['direct','reduced'],2e-6),
                         ('pair',['init','flux'],2e-9),('charges',['py','jz'],2e-10)]:
        h = len(d[key])//3
        for x,y in zip(d[key][h:2*h],d[key][2*h:]):
            scale = next(r['reduced'] for r in d[key] if r['n']==256 and
                         r['T']==y['T'] and r['j']==0) if key=='echo' else 1.
            for c in cols:
                check(key,(x[c]-y[c])/scale,tol)
    for r in d['algebra']:
        check('algebra',r['flux']-r['main']-r['error'],2e-11)
        need(abs(r['flux']-r['main'])<=r['bound']+2e-11 and abs(r['zz'])>1e-8,'bound')
    return errs


def mutations(d):
    for key,col in [('echo','reduced'),('pair','flux'),('charges','jz'),('algebra','main')]:
        copy=deepcopy(d)
        if key=='pair':
            copy[key][-1][col]*=-1
        else:
            copy[key][-1][col]+=.01
        yield copy
