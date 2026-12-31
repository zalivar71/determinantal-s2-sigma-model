from pathlib import Path
from math import sin, cos, pi, sqrt
from itertools import product
import json

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, indent=2, sort_keys=True, allow_nan=False)+'\n'


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def jet():
    v = (.3, -.4)
    cols = ((.2, -.1), (.6, .3), (.1, .2))
    a, b, c = [int(i == j)+sum(g[i]*g[j] for g in cols)-v[i]*v[j]
               for i, j in ((0, 0), (0, 1), (1, 1))]
    d = sqrt(a*c-b*b)

    def form(x):
        u, w = x
        return (c*u*u-2*b*u*w+a*w*w)/d

    spatial = sum(map(form, cols))
    energy = d+form(v)-1
    return [spatial+3*(1-d)-energy-(form(v)-spatial-2*((a+c)/d-2)),
            (a*c-b*b)/d**2]


def angles():
    out = [0.]*9
    n = 5
    for x, y, z, t in product((2*pi*i/n for i in range(n)), repeat=4):
        f = (cos(x)*sin(z), cos(y)*cos(z))
        g = ((-sin(x)*sin(z), 0), (0, -sin(y)*cos(z)), (cos(x)*cos(z), -cos(y)*sin(z)))
        r = dot(f, f)
        a, b, c = [sum(u[i]*u[j] for u in g)*sin(t)**2/2-f[i]*f[j]*cos(t)**2
                   for i, j in ((0, 0), (0, 1), (1, 1))]
        tr = a+c
        d4 = tr**2/8-(a*c-b*b)/2
        c4 = sin(t)**2*(r*tr-a*f[0]**2-2*b*f[0]*f[1]-c*f[1]**2)/6
        curvature = -r*sin(t)**2*tr/2
        scalar = (sin(x)**2*sin(t)**2-cos(x)**2*cos(t)**2)**2/8
        vals = [r, r*r, d4, c4, curvature, scalar]+[dot(u, u)*sin(t)**2/2-tr/2 for u in g]
        for j, value in enumerate(vals):
            out[j] += value/n**4
    return out


def circle(slopes):
    # Uniform measure in sigma, then convert to x.
    pairs = [(1/sqrt(1+s*s), s/sqrt(1+s*s)) for s in slopes]
    norm = xx = yy = e = 0.
    for (a, b), (c, l) in product(pairs, repeat=2):
        j, u = (a+c)/2, (a-c)/2
        g = (b-l)/(2*j)
        v = (b+l)/2-u*g
        d = sqrt(1+g*g-v*v)
        norm += j
        xx += j*(g*g/d+1-d)
        yy += j*(1-d)
        e += j*(d+v*v/d-1)
    return [e/norm, xx/norm, yy/norm, (xx+2*yy)/(3*e)]


def compute_data():
    return dict(jet=jet(), angles=angles(), mixed=circle([.75, -.75, 4/3, -4/3]),
                zero=circle([sqrt(3), -sqrt(3)]), high=circle([sqrt(8), -sqrt(8)]))

replay_data = compute_data
