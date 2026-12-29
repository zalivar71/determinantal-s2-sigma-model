from pathlib import Path
import math
import json
import numpy as np

P = Path(__file__).resolve().parents[1]
PI = math.pi
E = np.eye(3)
e = E[0]


def encode(data):
    return json.dumps(data, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n'


def cross(x):
    a, b, c = x
    return np.array([[0., -c, b], [c, 0., -a], [-b, a, 0.]])


def rotation(x):
    t = math.sqrt(x @ x)
    if t == 0:
        return E
    A = cross(x/t)
    return E+math.sin(t)*A+(1-math.cos(t))*(A @ A)


def mono(a, lam):
    h = math.sqrt(1-a*a)
    t = rotation(2*PI*np.array([a, 0., lam*h]))@rotation(-2*PI*a*e)
    def block(n):
        b = E
        for j in range(n):
            z = rotation(2*PI*j/n*e)
            b = b @ z @ t @ z.T
        return b
    r = rotation(-2*PI*a*e)
    u, v = block(2), block(3)
    # reverse whole double block, then place after the triple
    rev = (r @ r)@u.T@(r @ r).T
    five = v@(r @ r @ r).T @ rev@(r @ r @ r)
    return np.stack((t, u, t @ t.T, five))


def spectral(a):
    t = mono(a, 1)
    h = 1e-5
    k = (mono(a, 1+h)-mono(a, 1-h))/(2*h) @ t.transpose(0, 2, 1)
    return dict(a=a, J=k[:, 2, 1].tolist(),
                half=[float(np.linalg.norm(x-E)) for x in mono(a, .5)],
                end=max(np.linalg.norm(x @ e-e) for x in t))


def coefficient(a):
    h = math.sqrt(1-a*a)
    if a == 0:
        return 0j
    t = 2*PI*a
    av = h*complex(math.sin(t), 1-math.cos(t))/a
    beta = h*h*(t-math.sin(t))/(2*a*a)
    return 3j*beta*av


def rhs(v, step):
    y = -step*(np.cumsum(v)-.5*v)
    z = -(v.conjugate()*y).imag
    beta = step*(np.cumsum(z)-.5*z)
    return -v-1j*beta*v


def path(a, n, back=False):
    dt = 2*PI/n
    v = math.sqrt(1-a*a)*np.exp(1j*a*dt*(np.arange(n)+.5))
    return np.concatenate([v, -v[::-1] if back else -v]), dt


def motion(a, n, back):
    v, dt = path(a, n, back)
    aim = 0j if back else coefficient(a)
    got = -dt*np.sum(rhs(v, dt))
    outputs = []
    for s in (.002, .001):
        w = v.copy()
        h = s/4
        for _ in range(4):
            k1 = rhs(w, dt)
            k2 = rhs(w+h*k1/2, dt)
            k3 = rhs(w+h*k2/2, dt)
            k4 = rhs(w+h*k3, dt)
            w += h*(k1+2*k2+2*k3+k4)/6
        outputs.append(abs(dt*np.sum(w))/s)
    return dict(a=a, n=n, back=back, start=abs(dt*np.sum(v)),
                aim=[aim.real, aim.imag], got=[got.real, got.imag], slope=outputs)


def totals(n):
    x, wt = np.polynomial.legendre.leggauss(n)
    sums = np.zeros(4)
    for t, w in zip(x, wt):
        a = float(t+(1-t*t)*(1-3*t*t)/8)
        v, dt = path(a, 1024)
        d = -dt*np.sum(rhs(v, dt))
        sums += 2*PI*w*np.array([abs(coefficient(a))**2/2, abs(d)**2/2,
                                 spectral(a)['J'][1], 4*PI*dt*np.sum(abs(v)**2)])
    return dict(n=n, K=sums[0], direct=sums[1], axial=sums[2], cost=sums[3])


def compute():
    angles = [-.7, -.25, 0., .25, .7]
    return dict(mono=[spectral(a) for a in angles],
                evolution=[motion(a, n, back) for n in (256, 1024) for a in angles for back in (False, True)],
                integral=[totals(n) for n in (32, 64)])
