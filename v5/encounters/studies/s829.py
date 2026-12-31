import json
import math
from pathlib import Path

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, ensure_ascii=False, sort_keys=True, allow_nan=False, indent=2)+'\n'


def compute_data():
    a, b, V, M = .6, .8, 3., 3.
    d = {k: [] for k in ('work','charge','core','wa','ws','outer','current','speeds','weighted','side')}
    for s in (.8, .4, 0., -.6, .6):
        c = math.sqrt(1-s*s)
        C = (V+M)*s/c
        Q = C-V*a/b
        d['work'].append(math.hypot(V+M,C)-V/b-a*Q)
        d['charge'].append(Q)
        d['core'].append((s-a)**2/(c*(1-a*s+b*c)))
        u = (math.asin(a)-math.asin(s))/2
        z = math.asin(a)-u
        w = math.sin(u)**2/(math.cos(z)*math.cos(u))
        d['wa'].append(w)
        d['ws'].append(w)
        d['outer'].append(b*w)
        d['current'].append((b+c)*w/(s-a) if s != a else 0.)
    r = 1.3
    for pr, mr in ((1.2,-2.1), (-.8,.7)):
        x, y = .4, -.7
        B = (math.sin(x)-math.sin(y))/r
        Br = (math.cos(x)*pr-math.cos(y)*mr-B)/r
        H = math.cos(x)+math.cos(y)
        d['speeds'].extend([B+math.cos(y)*pr, B-math.cos(x)*mr])
        for slope in (pr, mr):
            d['weighted'].append(H*Br-(math.sin(x)+math.sin(y))*B*slope)
    # outer q excess, independent of the interior term
    d['side'].append((-.4-a)*(.3-a/b))
    return d

replay_data = compute_data
