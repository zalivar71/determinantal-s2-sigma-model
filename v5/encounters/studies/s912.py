from pathlib import Path
from math import sqrt, cos, pi
import json

p = Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + '\n'


def compute_data():
    a, lam, gamma, delta = .1, .01, 2, .05
    b = sqrt(1-a*a)
    D = sqrt(1+lam*lam)
    v = 1-1/gamma
    A, B = (1+delta)/2, (1-delta)/2
    k1 = gamma*a
    k2 = a*A/(A-b*B)-k1
    eps = .04
    K = (k1+k2)/2 + sqrt((k2-k1)**2/4-eps**2/2)

    def jet(c, k):
        z = -k*sqrt(c)
        speed = -z
        u = 1+lam*lam
        t = 1+z*z-speed*speed
        d = sqrt(u*t)
        pz = d*speed/t
        return d, d+pz*(speed-a*sqrt(c))-b, -z*pz, -z*d*(speed-a*sqrt(c))/t

    def Q(k):
        _, w0, s0, _ = jet(1,k)
        _, w1, s1, _ = jet(delta,k)
        return (b*(s0-s1)-w0-w1)/(2*D)

    out = {'jet': list(jet(.65,k2)), 'roots': [k1,k2,Q(k1),Q(k2),Q(a)]}
    out['phase'] = [sum(Q(K+eps*cos(t+j*2*pi/3)) for j in range(3))/3
                    for t in (0., .4, 1.3)]
    out['change'] = [jet(.65,k)[1] for k in (K-eps,K+eps)]
    rel = []
    for c,k in [(delta/2,k1),(1,k1),(delta/2,k2),(delta/2,K-eps)]:
        _, w, _, F = jet(c,k)
        rel.append(F/w-v)
    out['relative'] = rel
    T = 2/rel[2]
    shift = (rel[2]+v)*T
    out['overlap'] = [max(0.,min(1+shift,1+v*T)-max(shift,v*T))]
    _, w, _, F = jet(.65,k2)
    out['label'] = [w/(D-b), -F/(D-b)]
    return out

replay_data = compute_data
