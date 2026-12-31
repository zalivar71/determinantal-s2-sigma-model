from pathlib import Path
import json
from math import sqrt, sin

p = Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + '\n'


def compute_data():
    a,b = .6,.8
    out = {}
    for key,k in [('contact',.75),('side',.5)]:
        d = sqrt(1+k*k)
        w,F = d-b,a*k/d
        out[key] = [w,F,1-d*F/w]
    for name,k in [('first',.75),('other',-.75)]:
        f = .1
        g = (k,-f)
        d = sqrt(1+sum(v*v for v in g)-f*f)
        Pi = f/d
        w = d+Pi*(f-a)-b
        F = [-v*(f-a)/d for v in g]
        entry = [w]+F
        for direction in (b,-b):
            gp = direction*k
            drift = f+gp
            rhs = w*(1-direction**2-drift**2)
            rhs -= 2*((direction+k*drift)*(F[0]-w*direction)+g[1]*drift*F[1])
            entry.append(rhs)
        out[name] = entry
    delta = 1/4096
    h = sin(delta/2)**2/8
    r = h/2
    T = 2*delta/b
    gap = 2*sin(delta/4)**2
    diameter = 4*sin(delta)-r-h
    cost = T*T*256*(10**2+4*32)*h*h
    out['geometry'] = [h,gap,diameter]
    out['fraction'] = [1-cost/(h-r)**2,cost/diameter**2]
    return out

replay_data = compute_data
