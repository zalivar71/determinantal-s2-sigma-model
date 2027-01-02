import json
import math as m
from pathlib import Path
from random import Random

p = Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + '\n'


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def norm(a):
    return m.sqrt(dot(a, a))


def act(A, v):
    return [dot(row, v) for row in A]


def gram(x):
    return [[dot(a, b) for b in x] for a in x]


def det(A):
    if len(A) == 1:
        return A[0][0]
    return sum((-1)**i*a*minor(A, 0, i) for i, a in enumerate(A[0]))


def minor(A, i, j):
    return det([row[:j]+row[j+1:] for l, row in enumerate(A) if l != i])


def weights(T, S, G, v):
    b = m.sqrt(1-dot(v,v))
    def L(z):
        return [x-u*dot(v,z)/(1+b) for x,u in zip(z,v)]
    def inv(z):
        return [x+u*dot(v,z)/(b*(1+b)) for x,u in zip(z,v)]
    basis = [[float(i==j) for j in range(3)] for i in range(3)]
    def traction(z):
        a = inv(z)
        return L([x-dot(v,a)*u for x,u in zip(act(T,a), S)])
    actual = [traction(a) for a in basis]
    gp = [L(row) for row in G]
    static = gram(list(zip(*gp)))
    for i in range(3):
        static[i][i] += 1
    d = m.sqrt(det(static))
    err = max(abs(actual[i][j]-(i==j)+(-1)**(i+j)*minor(static,i,j)/d)
              for i in range(3) for j in range(3))
    axes = basis+[v, G[0], G[1]]
    tr = sum(actual[i][i] for i in range(3))
    loss = max(tr-dot(a,traction(a))/dot(a,a) for a in axes if norm(a)>0)
    return max(err,loss)/d


def probe(G, v, noise):
    K = gram(G)
    K[0][0] += 1
    K[1][1] += 1
    D = det(K)
    z = act(G, v)
    adj = [[K[1][1], -K[0][1]], [-K[1][0], K[0][0]]]
    gv = m.sqrt(D-dot(z, act(adj, z)))
    mom = [f-u/gv for f, u in zip(noise, act(adj, z))]
    kp = act(K, mom)
    h = m.sqrt(D+dot(kp, mom))
    e = h-1
    cols = list(zip(*G))
    S = [-dot(g, mom) for g in cols]
    E = e-dot(S, v)
    delta = E-(gv-1)
    # Derive all spacetime components from the original graph.
    metric = gram([[u/h for u in kp]]+cols)
    signs = [-1, 1, 1, 1]
    for i, s in enumerate(signs):
        metric[i][i] += s
    d = m.sqrt(-det(metric))
    T = [[s*(i == j)+(-1)**(i+j)*minor(metric, i, j)/d
          for j in range(4)] for i, s in enumerate(signs)]
    err = max(abs(a-b) for a, b in zip(T[0], [e]+S))/h
    T = [row[1:] for row in T[1:]]
    tr = sum(T[i][i] for i in range(3))
    J = [a-b-E*c for a, b, c in zip(S, act(T, v), v)]
    gap = (3*e-tr-4*(m.sqrt(D)-1))/h
    fail = tr-dot(S, v)+E
    if norm(noise) == 0:
        return [err, gap, max(norm(J), abs(delta), fail)/h, weights(T, S, G, v)]
    if delta <= 0:
        raise ValueError('loss')
    ratio = (1-dot(v,v))/(80*m.sqrt(e*delta))
    return [err, gap, norm(J)*ratio, max(0., fail)*ratio]


def jet():
    rng = Random(1015)
    def vec(n, size):
        return [size*rng.uniform(-1, 1) for _ in range(n)]
    err = eq = flux = stress = 0.
    gap = 1.
    extra = 0.
    for i in range(240):
        size = (.01, .3, 1., 3., 8.)[i%5]
        G = [vec(3, size), vec(3, size)]
        u = vec(3, 1)
        v = [x*(0., .6, .96)[i%3]/norm(u) for x in u]
        r, g, j, s = probe(G, v, vec(2, size))
        r0, g0, zero, w = probe(G, v, [0., 0.])
        extra = max(extra, w)
        err, gap = max(err, r, r0), min(gap, g, g0)
        eq, flux, stress = max(eq, zero), max(flux, j), max(stress, s)
    ref = probe([[2., 0., 0.], [0., 2., 0.]], [0., 0., 0.], [0., 0.])
    # Rank one along the impulse. Differentiate the exact trace in h.
    def trace(h):
        return 3-11/h+.8*(h*h-5)/h
    step = 1.e-6
    slope = (trace(m.sqrt(5)+step)-trace(m.sqrt(5)))/step
    return [err, gap, eq, flux, stress, ref[1], slope, extra]


def moment():
    # Test the two conservation identities on a finite sum of unit-speed streams.
    packets = [(2., .7, 1.), (1., -.4, -1.), (3., -1.6, 1.)]
    W = sum(a for a, x, u in packets)
    P = sum(a*u for a, x, u in packets)
    c, T = P/W, 7.
    def M(t):
        return .5*sum(a*(x+t*(u-c))**2 for a, x, u in packets)
    first = sum(a*x*(u-c) for a, x, u in packets)
    return [2*(M(T)-M(0)-T*first)/T**2, W-P*c, first]


def logs(speed):
    # W0=32, r=u=1 for the ball used to locate energy. Use log bounds only.
    W, u, V = 32., 1., 4*m.pi/3
    a = u/2
    V0 = 4*m.pi/3*max(a/2, W/(m.pi*a*a))**3
    h = u*V/(24*m.sqrt(W*(2*V0+W)))
    H = h+(8*m.pi*V0/u)**(1/3)
    q = u*h**3/(24*H)
    mass = (1-speed)*q*q/(2*H**3+W)
    log_ratio = 20*W/mass
    log_time = log_ratio+m.log(8*m.sqrt(3)*H*W/mass)
    # 1+T/L <= 2T/L
    lower = 2*m.log(mass)-m.log(4*W)-2*m.log(160/(1-speed**2)) \
        -2*(log_time-m.log(m.sqrt(3)*H))
    b = m.sqrt(1-speed**2)
    L = m.sqrt(3)*H
    duration = 8*L*W/(b*mass)
    gap = mass**2/(4*W*(100/b**3+80*duration/(b*b*L))**2)
    return [mass, log_time, lower, duration, gap]


def compute_data():
    return dict(jet=jet(), moment=moment(), logs=[logs(v) for v in (0., .8)])

replay_data = compute_data
