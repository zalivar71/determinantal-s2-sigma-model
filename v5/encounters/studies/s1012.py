import cmath
from decimal import Decimal as D, localcontext
import json
import math as m
from pathlib import Path

p = Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + '\n'


def dot(a, b):
    return (a.conjugate()*b).real


def slope(y, a, b):
    # The first coordinate is reconstructed from the two measured ones.
    def metric(u, v):
        return dot(u, v) + dot(y, u)*dot(y, v)/(1-abs(y)**2)
    s, t, u = metric(a, a), 1-2*metric(a, b), metric(b, b)
    return 2*s/(t+m.sqrt(t*t-4*u*s))


def jet(r):
    f, a = .7+.4j, 1.2-.5j
    h, dh = .2-.3j, -f*dot(f, a)/2
    target = dot(f, a)**2
    base = abs(a/r+f/(2*r*r))**2
    def diff(j):
        y = f/r+j*h/r**3
        v = 1.5*j*h/r**4+f/(2*r**2)
        return r**4*(slope(y, a/r+j*dh/r**3+v, -v)-base)
    return [diff(1), diff(0)-target, target]


def integral(x):
    # Meridian phi=f/r. Integrate the exact small root on a fixed q.
    n = 512
    samples = []
    for i in range(n):
        s = (i+.5)/n
        a = m.sin(m.pi*s)
        f, df = a**4, 4*m.pi*a**3*m.cos(m.pi*s)
        r = (x-s)/2
        y = m.sin(f/r)
        b = m.cos(f/r)*f/(2*r*r)
        u = slope(y, m.cos(f/r)*df/r+b, -b)
        samples.append((u, (s*df)**2))
    e0 = 5*m.pi**2/8
    e2 = m.fsum(b for a, b in samples)/n
    return (x**4*(m.fsum(a for a, b in samples)/n-4*e0*(1+1/x)/x**2)
            - 12*e2 + 8*35/128)


def invert(z, v, k, shift):
    # Forward map with an extra fifth-order term, then implicit inversion.
    with localcontext() as ctx:
        ctx.prec = 55
        a, v = D('0.76'), D(v)
        def value(y):
            q = y-shift
            x = q
            for _ in range(10):
                x = q-a/x**2-3*a*v/x**4-1/x**5
            return k/(1-2*a/x**3-12*a*v/x**5-5/x**6)
        g = [value(shift+D(z)+D(i)/10) for i in range(-3, 4)]
        def diff(row, div, order):
            return sum(c*y for c, y in zip(row, g))*10**order/div
        u = diff([-1, 9, -45, 0, 45, -9, 1], 60, 1)
        w = diff([2, -27, 270, -490, 270, -27, 2], 180, 2)
        t = diff([1, -8, 13, 0, -13, 8, -1], 8, 3)
        length = -4*u/w
        return [float(-u/g[3]*length**4/6-a),
                float(4*length**2/5*(u*t/w**2-D('1.25'))-v)]


def read(k, yaw, psi, beta):
    step = m.pi/(2*k)
    def obs(s):
        x = beta*s + .01*s*s
        phase = psi*x
        return (.3+.2j+s*.1 + .02*cmath.exp(1j*(yaw+.54*s))
                * (1+.1*s)*m.cos(k*phase+.3))
    def filt(j):
        return sum((-1)**i*m.comb(82, i)*obs((j+2*i-82)*step)
                   for i in range(83))/2**82
    b = [filt(j) for j in (-1, 0, 1, 2)]
    den = 2*(abs(b[1])**2+abs(b[2])**2)
    return m.acos(sum(dot(b[j], b[j-1]+b[j+1]) for j in (1, 2))/den)/step/k


def compute_data():
    sizes = [40, 80, 160, 320]
    return dict(jet=[jet(r) for r in sizes],
                integral=[integral(r) for r in sizes],
                inverse=[[invert(r, v, k, m0) for r in sizes]
                         for v, k, m0 in [(-1, 19, -87), (1, 43, 251)]],
                reader=[[read(k, .1, 1, 1.07)-1.07,
                         read(k, 2., 1, 1.07)-read(k, .1, 1, 1.07),
                         read(k, 1., 1.07/.97, .97)-1.07,
                         read(k, 1., 1, .97)-1.07]
                        for k in (1000, 2000, 4000, 8000)])

replay_data = compute_data
