import json
import math
from pathlib import Path

p = Path(__file__).resolve().parents[1]
pi = math.pi


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + '\n'


def quad(fn, n=128):
    return math.fsum(fn(i/n)*(1 if i in (0, n) else 4 if i%2 else 2)
                     for i in range(n+1))/(3*n)


def height(r, q):
    def value(t):
        if t == 0:
            return 1. if q == 1 else 0.
        return 2*t*q/math.sqrt(1-(q*(1-t*t)**2)**2)
    return r*quad(value)


def price(r, u):
    low, high = 0., 1.
    if u < height(r, 1):
        for _ in range(50):
            mid = (low+high)/2
            if height(r, mid) > u:
                high = mid
            else:
                low = mid
    q = high
    extra = max(0., u-height(r, q))
    def density(t, primal):
        d = math.sqrt(1-(q*(1-t*t)**2)**2)
        if primal and d == 0:
            return 1.
        return 2*t*q*q/(1+d)/(d if primal else 1.)
    c = q*r*r
    first = c*u-r**3*quad(lambda t: density(t, False))
    second = r**3*quad(lambda t: density(t, True), 256)+r*r*extra
    return 4*pi*first, 4*pi*second, c, extra


def motion(r, u, v):
    def F(t):
        b = math.sqrt(1-t*t)
        return b*price(r/b**(1/3), u)[0]
    b = math.sqrt(1-v*v)
    a = r/b**(1/3)
    q = price(a, u)[2]/a**2
    def integrand(t):
        if t == 0:
            return 1. if q == 1 else 0.
        return 2*t*q*q/math.sqrt(1-(q*(1-t*t)**2)**2)
    act = 4*pi*v/(3*b)*a**3*quad(integrand, 256)
    step = 1.e-5
    deriv = (F(v-step)-F(v+step))/(2*step)
    d = price(a, u)[3]
    scale = 4*pi*v/(3*b)
    return [act, deriv, act+scale*a*a*d]


def finite_layer(eta):
    r, u, v = .94, 2., .61
    b = math.sqrt(1-v*v)
    a = r/b**(1/3)
    # s=a/(1-t*t), q=1. Cancel t analytically in the lower end.
    t0 = math.sqrt(eta/(a+eta))
    def density(t):
        j = (1-t*t)**2
        return 2/math.sqrt((2-t*t)*(1+j))
    tail = (1-t0)*quad(lambda t: density(t0+(1-t0)*t), 256)
    slope = (u-a*tail)/eta
    ramp = (a*a+a*eta+eta**2/3)*eta*slope**2/math.hypot(1, slope)
    return 4*pi*v/(3*b)*(ramp+a**3*tail)


def pair(sign, D):
    # Scalar profiles with their own height correction plus quadratic overlap.
    a, b = .75, .58
    u, v = .4, 1.25
    A, B = price(a, u), price(b, v)
    X = price(a, u-sign*B[2]/D)
    Y = price(b, v-sign*A[2]/D)
    mean = quad(lambda t: 1/math.sqrt(D*D+b*b-2*D*b*(2*t-1)))
    cross = sign*4*pi*X[2]*Y[2]*mean
    return (X[1]-A[0]+Y[1]-B[0]+cross)*D/(4*pi*A[2]*B[2])


def small(eps):
    r, D = 1., 8.
    bound = 4*pi*r*(1+r/D)/(1+r/(D+r))**2
    return [(2*price(r, eps)[0]/eps**2-bound)/(4*pi*r),
            1-price(r, eps)[0]/(2*pi*r*eps*eps)]


def compute_data():
    return dict(layer=[finite_layer(1/n) for n in (32,64,128,256,512)],
                single=[price(.9, u) for u in (.53, height(.9, 1), 2.)],
                motion=[motion(.94, u, .61) for u in (.5, 2.)],
                pair=[[pair(sign, D) for D in (32, 64, 128, 256)] for sign in (-1, 1)],
                small=[small(eps) for eps in (.4, .2, .1, .05)])

replay_data = compute_data
