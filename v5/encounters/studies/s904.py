from pathlib import Path
from math import cos, sin, sqrt, pi, dist
import cmath
import json

p = Path(__file__).resolve().parents[1]
k, m = 1.4, .9


def encode(d):
    return json.dumps(d, indent=2, sort_keys=True, allow_nan=False)+'\n'


def gauss(n=12):
    for i in range(n):
        x = cos(pi*(i+.75)/(n+.5))
        for _ in range(9):
            a, b = 1, x
            for j in range(2, n+1):
                a, b = b, ((2*j-1)*x*b-(j-1)*a)/j
            slope = n*(a-x*b)/(1-x*x)
            x -= b/slope
        yield x, 2/((1-x*x)*slope*slope)


def wave(t):
    w = sqrt(k*k+m*m)
    return cos(w*t)+1j*k*sin(w*t)/w, 1j*m*sin(w*t)/w


def ramp(t):
    return t, 0


def source(t):
    return 1-1j*k*t, -1j*m*t


def transform(t, func, sharp=False):
    x, y = func(t)
    for z, weight in gauss():
        l = t*z
        u, h = (t+l)/2, (t-l)/2
        term, a, c = .5, 0., -.5
        for n in range(1, 16):
            a += term*m*m*u/n
            term *= m*m*u*h/(n*n)
            c -= term
        d = (-1j if sharp else 1j)*m*c
        X, Y = func(l)
        x += weight*t*(a*X+d*Y)
        y += weight*t*(a*Y+d*X)
    return x, y


def test(t):
    x, y = transform(t, wave)
    h = .0005
    a, b = transform(t, ramp)
    c, d = transform(t, source, True)
    dif = [0j, 0j]
    for j, scale in [(-2, 1), (-1, -8), (1, 8), (2, -1)]:
        for i, val in enumerate(transform(t+j*h, ramp)):
            dif[i] += val*scale/(12*h)
    return [abs(x-cmath.exp(1j*k*t)), abs(y), abs(dif[0]-1j*k*a-c),
            abs(dif[1]+1j*k*b-d)]


def envelope():
    v, freq = .6, 1.25
    mass, wavenumber = 1., freq*v
    # g0 = y^2, solve for g1 by direct coefficients.
    h, s, y = .2, -.8, .7
    g, gy = y*y, 2*y
    time_slope = (v*v-1)/(1j*freq)
    j = g+h*s*time_slope
    dt = -v*h*gy+h*h*time_slope
    actual = (-freq*freq*j-2j*freq*dt+2*v*v*h*h
              + wavenumber**2*j-2j*wavenumber*h*gy-2*h*h+mass**2*j)
    return [abs(actual), abs(wavenumber/freq-v)]


def compute_data():
    a, b, z = (1., 0.), (0., -2.), (.4, -.7)
    return dict(left=test(-1.3), right=test(.85), middle=test(0.),
                envelope=envelope(), ends=[dist(z, a)+dist(z, b), dist(z, (0., 0.))])

replay_data = compute_data
