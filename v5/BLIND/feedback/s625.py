from copy import deepcopy
from math import sqrt
import numpy as np


def bump(s, center):
    x = 2*(s-center)
    y = 1/(1-x*x)
    b = np.exp(1-y)
    p = -4*x*y*y
    return b, p*b, b*(p*p-8*y*y-32*x*x*y**3)


def coefficients(count):
    z, w = np.polynomial.legendre.leggauss(count)
    y, w = (1+z)/2, w/2
    v = np.r_[3+y, 4/y][:, None]
    dv = np.r_[w, 4*w/y**2][:, None]
    width = np.minimum(v, 4)-3
    s, ds = 3+width*y, width*w
    r = (v+s)/2
    b, p, q = bump(s, 3.5)
    b0, p0, q0 = [np.r_[a, np.zeros(count)][:, None] for a in bump(3+y, 3.5)]

    def co(b, p, q):
        return -(b*b*q+4*b*p*p), 6*b*b*p, -2*b**3

    def integ(a):
        return np.sum(a*ds, axis=1, keepdims=True)/4

    h = -b0**3/(12*v**4)+integ(
        -4/3*b*p*p*(s**-3-r**-3)+8/15*b**3*(s**-5-r**-5))
    hd, hp, hpp = [np.zeros_like(v) for _ in range(3)]
    for j, (c, cv) in enumerate(zip(co(b, p, q), co(b0, p0, q0)), 4):
        hd += integ(c*2/(j-1)*(s**(1-j)-r**(1-j)))
        hp += integ(c/r**j)
        hpp += cv/(4*v**j)-integ(j/2*c/r**(j+1))

    s = 1+y
    f, p, _ = bump(s, 1.5)
    t = 3+y
    g, gp, _ = bump(t, 3.5)
    k = 16*np.sum(w*g*gp**2)
    hi = np.sum(w*(-g*gp**2/(3*t**3)+2*g**3/(15*t**5)))
    r = (s+v)/2
    weight = w*dv
    C = np.sum(weight*(-h)*f**4/(4*r**4))
    J = np.sum(weight*(-h)*(2*f*f*p*p/r**4-f**4/(2*r**6)))
    # Flat t,r derivatives at fixed (t,r). Raised gradient of f(s)/r.
    xt, xr = p/r, p/r-f/r**2
    ztt = hpp/r
    ztr = hpp/r-hp/r**2
    zrr = hpp/r-2*hp/r**2+2*hd/r**3
    C0 = -np.sum(weight*f*f*(xr*xr-xt*xt)*hd)
    J0 = -np.sum(weight*f*f*r*(xt*xt*ztt+2*xt*xr*ztr+xr*xr*zrr))
    return dict(N=count, C=C, J=J, k=k, hi=hi, C0=C0, J0=J0,
                hdiff=np.max(abs(h-hd)), hmax=np.max(h), hpmax=np.max(hp[count:]))


def scale(d, factor, delta=0.25):
    L = factor*sqrt(d['J']/d['C'])
    a = delta**4/L**8
    return dict(factor=factor, delta=delta, L=L, k=d['k']/L,
                m=a*(L*L*d['C']-d['J']), m0=a*(L*L*d['C0']-d['J0']),
                norm=a*(L*L*d['C']+d['J']))


def observation(row, axes, e, n, x):
    m, k, delta = row['m'], row['k'], row['delta']
    K = -delta**3*e-n
    U = n-(e.conjugate()*n).real*e
    tau = 4*k*x/(3*m)
    z = tau*m/k
    Y = K+z*U
    V = -4*K-3*z*U
    acceleration = 20*K+12*z*U
    slope = (V.conjugate()*acceleration).real/(8*x**11)
    spin = (Y.conjugate()*V).imag/z
    spin_flux = (Y.conjugate()*acceleration).imag/z
    def energy(u):
        return abs(K+u*U)**2/u**10
    step = 1.e-6
    numerical = (energy(x+step)-energy(x-step))/(2*step)
    return dict(delta=delta, axes=axes, x=x, tau=tau, G=energy(x), slope=slope,
                diff=numerical, spin=spin, flux=spin_flux)


def compute():
    grids = [coefficients(n) for n in (64, 128, 256)]
    sizes = [scale(grids[-1], factor) for factor in (0.5, 1., 2.)]
    axes = [('1,i', 1., 1j), ('1,-i', 1., -1j), ('i,1', 1j, 1.), ('1,1', 1., 1.)]
    rows = [observation(scale(grids[-1], 2., delta), *a, x)
            for delta in (0.25, 1.) for a in axes for x in (1., 1.125, 1.3)]
    return dict(grids=grids, sizes=sizes, times=rows)


def audit(d):
    def need(ok, what):
        if not ok:
            raise ValueError(what)
    g = d['grids']
    need([z['N'] for z in g] == [64, 128, 256], 'grids')
    a, b = g[-2:]
    err = max(abs(a[t]/b[t]-1) for t in ('C', 'J', 'hi', 'k'))
    raw = max(abs(b[t+'0']/b[t]-1) for t in ('C', 'J'))
    need(b['hi'] < 0 and min(b['C'], b['J'], b['k']) > 0, 'sign')
    need(b['hdiff'] < 1.e-8 and b['hmax'] < 1.e-12 and b['hpmax'] < 0, 'h')
    need(err < 2.e-6 and raw < 2.e-6, 'convergence')
    low, middle, high = d['sizes']
    need(low['m'] < 0 < high['m'] and abs(middle['m']) < 1.e-12*middle['norm'], 'zero')
    for s in d['sizes']:
        need(abs(s['m']-s['m0']) < 2.e-6*s['norm'], 'scale')
    need(len(d['times']) == 24, 'size')
    mapping = {'1,i': -1., '1,-i': 1., 'i,1': 1., '1,1': 0.}
    worst = 0.
    for t in d['times']:
        target = mapping[t['axes']]*t['delta']**3
        need(abs(t['spin']-target) < 1.e-11 and abs(t['flux']+8*target) < 1.e-11, 'moment')
        up = t['x'] == 1.125 and t['delta'] == 0.25 and target != 0
        need(t['slope'] > 0 if up else t['slope'] < 0, 'sign work')
        worst = max(worst, abs(t['slope']-t['diff']))
    need(worst < 1.e-7, 'slope')
    return dict(grid_error=err, source_error=raw, slope_error=worst,
                critical=middle['L'], growth=sum(t['slope'] > 0 for t in d['times']))


def mutations(d):
    for group, i, key in [('grids', -1, 'hi'), ('grids', -1, 'J0'),
                          ('times', 1, 'slope'), ('times', 0, 'spin')]:
        bad = deepcopy(d)
        bad[group][i][key] *= -1
        yield bad
