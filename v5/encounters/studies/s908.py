from pathlib import Path
from math import sqrt
from itertools import product
import json

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, indent=2, sort_keys=True, allow_nan=False)+'\n'


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def area(a, b):
    return a[0]*b[1]-a[1]*b[0]


def jet(g, h):
    # Tangent frame chosen so the target metric is the identity here.
    out = []
    for side in (-1, 1):
        col = (g, (-side*g[1], side*g[0]), h)
        vel = tuple(-x for x in h)
        X = ((-vel[1], vel[0]),)+col
        A = [sum(v[i]*v[j] for v in X) for i, j in product(range(2), repeat=2)]
        S = [-dot(vel, z) for z in col]
        B = [area(col[i-2], col[i-1]) for i in range(3)]
        energy = sqrt(1+dot(vel, vel)+sum(dot(z, z) for z in col)+dot(S, S)+dot(B, B))-1
        out.extend([energy, S[-1], abs(A[0]-energy)+abs(A[-1]-energy)+abs(A[1])+abs(A[2])])
        for sign in (side, -side):
            v = [(s+sign*b)/energy for s, b in zip(S, B)]
            out.extend(v)
            out.append(sum(abs(vel[i]+sum(v[j]*col[j][i] for j in range(3))) for i in range(2)))
        if not any(h):
            out.extend([dot(a, b)-dot(g, g)*(i == j)
                        for i, a in enumerate(col) for j, b in enumerate(col)])
    return out


def jacobian():
    a, b = .3, -.7
    rows = [(a, -b, .4), (b, a, -.9), (0., 0., 0.)]
    out = []
    for t in [-2, 0, 3]:
        x, y, z = [[(i == j)+t*w for j, w in enumerate(row)] for i, row in enumerate(rows)]
        out.append(sum(z[i]*(x[i-2]*y[i-1]-x[i-1]*y[i-2]) for i in range(3)))
    return out


def hessian():
    a, b = .7+.3j, -.2+.1j
    u, v, w = .3+.2j, .2-.8j, -.7+.4j
    # Basis L+, L-, E1, E2 with null product -2.
    H = [(a, 0, u, 1j*u), (0, b, v, 1j*v), (u, v, w, 1j*w), (1j*u, 1j*v, 1j*w, -w)]
    eta = [(0, -.5, 0, 0), (-.5, 0, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    contraction = sum(H[i][j]*H[k][l]*eta[i][k]*eta[j][l]
                      for i, j, k, l in product(range(4), repeat=4))
    return [contraction.real, contraction.imag, abs(sum(H[i][j]*eta[i][j]
            for i, j in product(range(4), repeat=2))), max(abs(row[2]+1j*row[3]) for row in H)]


def compute_data():
    zero = (0., 0.)
    return dict(oblique=jet((.6, .8), (-.2, .4)), stationary=jet((.6, .8), zero),
                null=jet(zero, (.6, .8)), determinant=jacobian(), contraction=hessian())

replay_data = compute_data
