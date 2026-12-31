from pathlib import Path
from fractions import Fraction as F
from math import comb, log
import json

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, indent=2, sort_keys=True, allow_nan=False)+'\n'


def polynomial(n, v):
    # Integral of (z*v+(1-z)*sign)^n in z, 0 to 1.
    def segment(d, sign):
        return sum(F(comb(d, j)*sign**(d-j), j+1)*(v-sign)**j
                   for j in range(d+1))

    nu = (segment(n, 1)+segment(n, -1))/2
    trace = F(1-n % 2, n+1)
    integrated = trace+v*(segment(n, 1)-segment(n, -1))/2
    direct = n*(segment(n-1, 1)-segment(n-1, -1))/2 if n else F(0)
    dilated = (n+1)*nu-v**n
    return [float(nu-integrated), float(direct-dilated)]


def angular():
    beta = .6
    f0 = log((1+beta)/(1-beta))/(2*beta)
    f2 = (f0-1)/beta**2
    direct = (3*f2-f0)/2
    series = sum(2*j*beta**(2*j)/((2*j+1)*(2*j+3)) for j in range(1, 36))
    return [direct, series, (1-beta**2)*direct]


def axes():
    # Azimuthal average for n=(sqrt(1-z^2)cos(t),sqrt(1-z^2)sin(t),z)
    vals = []
    for i in [0, 1]:
        total = F(0)
        for j in range(2):
            mean = F(3 if i == j else 1, 8)
            total += (-1)**j*mean*(1-F(2, 3)+F(1, 5))
        vals.append(float(total))
    return vals


def totals():
    a, b = F(3, 5), F(4, 5)
    e0, ef, v, q = F(2, 7), F(4, 11), F(2, 3), F(-1, 3)
    w = b*(e0+ef)
    d = q-a*w/b**2
    c = (1-v*v)/(a*b)
    nu = d+c*ef
    charge = a/b*(e0+ef)-c*ef+nu
    return [float(charge), float(w), float(nu)]


def compute_data():
    return dict(positive=sum([polynomial(n, F(2, 3)) for n in range(6)], []),
                negative=sum([polynomial(n, F(-1, 4)) for n in range(6)], []),
                angular=angular(), axes=axes(), totals=totals())

replay_data = compute_data
