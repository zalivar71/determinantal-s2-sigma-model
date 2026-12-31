from pathlib import Path
import json
from math import sqrt

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, indent=2, sort_keys=True, allow_nan=False) + '\n'


def compute_data():
    a, b = 3/5, 4/5
    mu, t = a/b, a/8
    k = t/(sqrt(1+t*t)+1)
    threshold = min(k/2, mu*sqrt(b*k/(8*a)), mu/2)
    d = {'cut': [t, k, threshold]}
    for i, n in enumerate((0., .28, sqrt(3/8), 1.)):
        K = sqrt(1-n*n)
        g = [(0., 0.), (0., 0.), (1., 0.)] if i == 1 else [
            (.3, -.4), (.2, .5), (-.8, .7)]
        x, y = (-.2, 0.) if i == 1 else (.7, -.1)
        u = 1+sum(r*r for r, s in g)
        v = 1+sum(s*s for r, s in g)
        c = sum(r*s for r, s in g)
        h = sqrt(u*v-c*c + x*x*u+2*x*y*c+y*y*v)
        w = h-a*K*x-b
        z, l = g[-1]
        r = w+b*(z*x+l*y)-a*K*z
        e, de = ((1., 0.), (1., 0.), (.5, -8.), (0., 0.))[i]
        f = sum(e*n**(2*j) for j in range(64))
        df = de*sum(n**(2*j) for j in range(64)) + sum(
            e*j*n**(2*j-2) for j in range(1, 64))
        curl = 2*n*(f-K*K*df)
        L = -r+a*(f-1)*K*z
        delta = sqrt((x-mu*K)**2+y*y+mu*mu*n*n)
        d['jet'+str(i)] = [h, w, r, L, delta, curl]
    # At zero G differentiate b(b-d)-a f_t in the speed direction.
    d['linear'] = [b*a/sqrt(1-a*a), -a]
    # Symmetric tent on [-1,1], value 1 at the origin.
    d['tent'] = [(2*sum(1/(i+1)*v for i, v in enumerate([1,-2,1])))**2,
                 2*(2*(1-1/2)), 2*(2*(1-1/2))]
    c, B = 1/2, 4
    # Divergence of Lambda G in the first component, Lambda_11=sqrt(1+c^2).
    d0 = sqrt(1+c*c)
    d['axis'] = [(4*c*d0-2*B*c*(d0-c*c/d0))/d0]
    return d

replay_data = compute_data
