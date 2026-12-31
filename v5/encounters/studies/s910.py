from pathlib import Path
import json
from math import sqrt

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, indent=2, sort_keys=True, allow_nan=False) + '\n'


def det(a, b, c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])
               for i in range(3))


def compute_data():
    d = {}
    a, b, c = (.6, 0, .8), (0, .6, .8), (-2/3, -2/3, 1/3)
    e = (0, 0, 1)
    J = det(a, b, c)
    d['triangle'] = [J, det(e,b,c)/J, det(a,e,c)/J, det(a,b,e)/J, det(b,a,c)]
    d['axis'] = [det((0,0,n), (2*t,0,0), (0,-1,0))
                 for n in (1,-1) for t in (-1,1)]
    R, u = 3, .25
    d['pair'] = [sum(side for side in (-1,1)),
                 sum(side*(R+side*u)**2 for side in (-1,1))]
    # Map (r,z) -> ((r-R)^2+m,z), 0<=X<=D, 0<=z<=1. Integrate in r.
    m, D = .25, .5
    def primitive(q):
        return R**2*q**2+4*R*q**3/3+q**4/2
    q = sqrt(D-m)
    d['after'] = [m, primitive(q)-primitive(-q)]
    # For B_rz=2(r-t), B_tz=1-2(r-t), omit the common factor pi.
    t = .25
    edge = R**2*(1-2*(R-t))
    bulk = -2*((1+2*t)*R**2/2-2*R**3/3)
    d['time'] = [edge, bulk, edge+bulk]
    # tau_z = r^2*(R-r)
    d['space'] = [2*R*R**4/4-3*R**5/5]
    # Three tangent columns and one canonical momentum
    G = ((.25,-.5), (.7,.3), (.2,.9))
    x, y = .4, -.6
    U, V = [1+sum(g[i]**2 for g in G) for i in (0,1)]
    C = sum(i*j for i,j in G)
    h = sqrt(U*V-C**2+U*x*x+2*C*x*y+V*y*y)
    vt = ((U*x+C*y)/h, (C*x+V*y)/h)
    d['jet'] = [h, vt[0]*G[2][1]-vt[1]*G[2][0]]
    c = .75
    d['accel'] = [sum(2*c for _ in range(k)) for k in (2,1)]
    return d

replay_data = compute_data
