from pathlib import Path
import math
import json
import numpy as np

p = Path(__file__).resolve().parents[1]
pi = math.pi


def encode(data):
    return json.dumps(data, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n'


def coeff(b):
    t = 2*pi*b
    z = np.where(b == 0, 1., b)
    d = (1-b*b)*(t-np.sin(t))/z**2
    ell = -2*d*(1-b*b)*(pi*np.sinc(b))**2
    return d, ell


def dot(x, y):
    return (x*y).sum(axis=-1, keepdims=True)


def develop(c):
    # Transport all later chord logarithms backwards on the polygon.
    y = np.zeros_like(c[0])
    for u, v in zip(c[-2::-1], c[:0:-1]):
        co = dot(u, v)
        t = v-co*u
        sn = np.sqrt(dot(t, t))
        y = y-dot(y, u)/(1+co)*(u+v)+np.arctan2(sn, co)/sn*t
    return dot(y, y)[:, 0]


def solve(n, delta, winds=False):
    if winds:
        phi = np.arange(12)*pi/6
        az = np.r_[phi, -phi]
        b = np.full_like(az, .25)
        sign = np.ones_like(b)
    else:
        b = np.tile([-.6, -.25, 0., .25, .6], 3)
        sign = np.repeat([1., -1., 0.], 5)
        az = 0*b
    e = np.array([1., 0., 0.])
    z = np.sqrt(1-b*b)
    axis = np.stack([b, z*np.cos(az), z*np.sin(az)], axis=-1)
    t = np.linspace(0, 2*pi, n+1)[:, None, None]
    f = e*np.cos(t)+np.cross(axis, e)*np.sin(t)+axis*b[:, None]*(1-np.cos(t))
    h = delta*np.concatenate([np.zeros_like(t)*sign[:, None],
                              (np.cos(t)-1)*np.abs(sign[:, None]),
                              np.sin(t)*sign[:, None]], axis=-1)
    r = np.sqrt(dot(h, h))
    g = e*np.cos(r)+h*np.sinc(r/pi)
    u = np.empty((n+1, n+1, len(b), 3))
    u[:, 0], u[0, :] = f, g
    for level in range(2, 2*n+1):
        i = np.arange(max(1, level-n), min(n, level-1)+1)
        j = level-i
        a = u[i-1, j-1]
        m = u[i-1, j]+u[i, j-1]
        u[i, j] = 2*dot(m, a)/dot(m, m)*m-a
    if winds:
        shift = u[-1, -1]-u[-1, 0]
        v = (shift[:, 1]+1j*shift[:, 2]).reshape(2, -1)
        return dict(winding=(np.angle(np.roll(v, -1, axis=1)/v).sum(axis=1)/(2*pi)).tolist(),
                    margin=float(np.min(abs(v))/(pi*delta**2)))

    def maxabs(x):
        return float(np.max(np.abs(x)))

    # C = integrated product of centered differences from the two diagonals.
    m = u[1:, 1:]-u[:-1, :-1]
    l = u[1:, :-1]-u[:-1, 1:]
    c = ((dot(m, m)-dot(l, l))/4).sum(axis=(0, 1))[:, 0]
    a2 = develop(u[:, -1])
    end = u[-1, -1, :, 1]+1j*u[-1, -1, :, 2]
    base = b[:5]
    d, ell = coeff(base)
    ztheory = z[:5]*np.exp(-1j*pi*base)*2*pi*np.sinc(base)
    mu = pi*delta**2

    def odd(x):
        return (x[:5]-x[5:10])/(2*mu)

    # Read the first variation in two independent incoming directions.
    probe = u[-1, [n//4, n//2], :, 1]+1j*u[-1, [n//4, n//2], :, 2]
    s0 = np.array([-1+1j, -2])[:, None]
    first = probe[:, :5]/(delta*s0)
    err = dict(C=maxabs(odd(c)-d), Z=maxabs(odd(end)-ztheory),
               L=maxabs(odd(a2)-ell), phase=maxabs(first-np.exp(-2j*pi*base)))
    const = maxabs(dot(u, u)-1)
    for j in [0, 1]:
        diff = np.diff(u, axis=j)
        sq = dot(diff, diff)
        const = max(const, maxabs(sq-np.take(sq, [0], axis=1-j)))
    return dict(n=n, delta=delta, err=err, invariant=const,
                zero=maxabs(u[:, :, 10:]-f[:, None, 10:]),
                C=odd(c).tolist(), L=odd(a2).tolist(), Z=np.abs(odd(end)).tolist())


def sums(n, d):
    b, w = np.polynomial.legendre.leggauss(n)
    D, ell = coeff(b)
    m = b*(1-b*b)
    ratio = (w@(m*D))/(w@(D*D))
    y = (b[:, None]+1)*(b+1)/2-1
    s = b+d*(b+1)/2*((y*(1-y*y)-ratio*coeff(y)[0])@w)
    ds = 1+d*(m-ratio*D)
    area = 2*pi*w*ds
    radial = float(area@(s*D))
    angular = float(8*pi*pi*(w@(1-s*s)))
    other = float(8*pi*(area@(s*b)))
    trace = float(area@(s*ell)/2)
    shape = np.exp(-4/(1-b*b))
    price = 4*pi*(2*pi)**2*(w@(shape**2)/2)/(w @ shape/2)**2
    return dict(price=float(price), ratio=float(pi*(radial+angular)/price),
                n=n, d=d, W=float(area @ D), I=float(2*pi*(area @ m)), radial=radial,
                angular=angular, by_parts=other, K=radial+angular, trace=trace,
                speed=radial+angular+trace, min_ds=float(ds.min()))


def first():
    return dict(rect=[solve(n, 4.8/n) for n in (80, 160, 320)],
                turn=solve(80, .06, True),
                sphere=[sums(n, d) for n in (64, 128) for d in (0., .1, -.1)])


def compute():
    data = first()
    data['control'] = [solve(n, delta) for n, delta in
                       [(320, .0075), (320, .00375), (160, .00375)]]
    return data


def original(d):
    return dict(rect=d['rect'], turn=d['turn'],
                sphere=[{k: v for k, v in row.items() if k not in ('price', 'ratio')}
                        for row in d['sphere']])
