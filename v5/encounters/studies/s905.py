from pathlib import Path
from math import hypot, sqrt, cos, sin
from fractions import Fraction as F
import json

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, indent=2, sort_keys=True, allow_nan=False)+'\n'


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]


def combine(c, x, s, y):
    return [c*i+s*j for i, j in zip(x, y)]


def mech():
    out = []
    for c, s in [(.8, .6), (0., 1.)]:
        P, J = [0.]*3, [0.]*3
        for sign, mass in [(1, .7), (-1, .3)]:
            d, f = [c, sign*s, 0.], [-s, sign*c, 0.]
            x = cross(d, f)
            P = combine(1, P, mass, d)
            J = combine(1, J, mass, cross(x, d))
        z, t = dot(P, P), dot(J, J)
        out += [sqrt((z+t+hypot(z-t, 2*dot(P, J)))/2), hypot(*combine(c, P, -s, J))]
    return out


def price():
    a, b, v, M = .6, .8, 11., 1.3
    x, y, z = 2., -.7, -1.5
    e = hypot(v+M, x, y, a*v/b+z)
    h = v/b+a*z+b*M
    return [(e-h)*(e+h), (b*z-a*M)**2+x*x+y*y]


def phase():
    a, b = .6, .8
    out = []
    for t in [.15, -.17]:
        q = (a-b*t)/(b+a*t)
        h = hypot(1, q)*hypot(1, t)
        out += [h-a*q-b+b*t*q-a*t, q-a/b+t/b**2-a*t*t/(b*b*(b+a*t)),
                -q*t+a*t/b-t*t/(b*(b+a*t))]
    return out


def radial():
    a, b, h = .6, .8, .0001
    x, y, z = .4, -.9, 1.1

    def derivative(t):
        m = [x*t, y*t, a/b+z*t]
        return dot(m, [x, y, z])/hypot(1, *m)-a*z

    value = sum(weight*derivative(j*h) for j, weight in
                [(-2, 1), (-1, -8), (1, 8), (2, -1)])/(12*h)
    return [value, derivative(0)]


def scales():
    # Powers of R. A box has volume proportional to R times eta squared.
    out = []
    for eta, count, mass, slope in [(-F(1, 4), 0, 0, -3),
                                     (-F(4, 3), F(7, 6), -1, -2)]:
        total = count+1+2*eta
        out.extend(map(float, [total, (mass-total)/2, slope+eta+3]))
    return out


def compute_data():
    return dict(mech=mech(), price=price(), phase=phase(), radial=radial(), scales=scales())

replay_data = compute_data
