from pathlib import Path
import math
import json
import numpy as np

P = Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n'


def integrals(n):
    nodes, w = np.polynomial.legendre.leggauss(n)
    t = (1+nodes)/2
    # 1/X = 1-t²
    u = 1-t*t
    r = np.sqrt((2-t*t)*(1+u*u))
    weight = w/r
    c = np.sum(weight)
    price = np.sum(weight/(1+t*r))
    # 1/X = 1-t²/2 reaches 1/2
    z = 1-.5*t*t
    time = .5*np.sum(w/np.sqrt((1-.25*t*t)*(1+z*z)))
    return dict(n=n, C=c, price=price, time=time)


def inverse(n, k, time):
    def rhs(x):
        return np.array([x[1], 2*(1+x[1]**2)/x[0]])
    h = -math.sqrt(k)*time/n
    x = np.array([math.sqrt(k), 0.])
    for _ in range(n):
        k1 = rhs(x)
        k2 = rhs(x+h*k1/2)
        k3 = rhs(x+h*k2/2)
        k4 = rhs(x+h*k3)
        x += h*(k1+2*k2+2*k3+k4)/6
    f = 1/x[1]
    return dict(n=n, k=k, x=x[0], xy=x[1], flux=f/math.sqrt(1+f*f),
                work=math.sqrt(1+f*f)-1)


def expansion(n):
    u = np.zeros(n+1)
    u[0] = 1
    for i in range(n-1):
        u[i+2] = 2*np.convolve(u, np.convolve(u, u))[i]/((i+1)*(i+2))
    return u


def convex(a, delta, c, offset, mult, co):
    omega = .8*a
    limit = c*(a*a-.5*omega**2)
    ddz = -.5*omega**2*c-mult*limit
    def metric(t, f):
        m = np.sqrt(np.cos(omega*t))
        mt = -.5*omega*np.sin(omega*t)/m
        q = f/(delta*m)-c
        u = np.polynomial.polynomial.polyval(q, co)
        du = np.polynomial.polynomial.polyval(q, co[1:]*np.arange(1, len(co)))
        r = delta*m*u
        rt, rf = delta*mt*(u-(q+c)*du), du
        return np.array([[-1+rt*rt+(a*np.cos(f))**2, rt*rf, 0],
                         [rf*rt, 1+rf*rf, 0], [0, 0, r*r]])
    f = delta*(c-offset)
    g = metric(0., f)
    step = 1.e-24
    dg = np.stack((metric(1j*step, f).imag/step, metric(0., f+1j*step).imag/step,
                   np.zeros_like(g)))
    inv = np.linalg.inv(g)
    xi = np.array([1., 0., math.sqrt(-g[0, 0]/g[2, 2])])
    conn = 0.
    for i in range(3):
        for j in range(3):
            for l in range(3):
                conn += xi[i]*xi[j]*.5*inv[1, l]*(dg[i, j, l]+dg[j, i, l]-dg[l, i, j])
    return dict(a=a, delta=delta, offset=offset, mult=mult,
                scaled=ddz+conn/delta, null=abs(xi @ g @ xi))


def jets():
    a = .6
    b = math.sqrt(1-a*a)
    for q in (0., .4, -.4):
        p = -math.sqrt(1+(q/b)**2)
        v = np.array([0., a])
        grad = np.array([p, q])
        c = np.eye(2)+np.outer(grad, grad)-np.outer(v, v)
        d = math.sqrt(np.linalg.det(c))
        norm = d*np.linalg.solve(c, grad)
        yield dict(q=q, p=p, root=d, Af=norm[0], At=norm[1])


def compute():
    q = [integrals(n) for n in (32, 64)]
    c, t = q[-1]['C'], q[-1]['time']
    series = expansion(26)
    near = []
    for h in (1e-2, 1e-4, 1e-6, 1e-8):
        x = 1+h
        fr = -1/math.sqrt(h*(2+h)*(x*x+1))
        root = math.hypot(1., fr)
        near.append(dict(h=h, fr=fr, root=root, flux=fr/root, work=root-1))
    return dict(quadrature=q, near=near, jets=list(jets()),
                inverse=[inverse(n, k, t) for k in (1., .6) for n in (32, 64)],
                convex=[convex(a, delta, c, offset, m, series)
                        for a in (.6, .9) for offset in (0., .1)
                        for m in (.5, 1.5) for delta in (.04, .02, .01)])
