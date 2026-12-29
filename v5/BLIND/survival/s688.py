import json
from pathlib import Path
import numpy as np

P = Path(__file__).resolve().parents[1]
PI = np.pi


def encode(data):
    return json.dumps(data, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n'


def grid(nr, na):
    t, weights = np.polynomial.legendre.leggauss(nr)
    r = (1+t)/(1-t)
    z = r[:, None]*np.exp(2j*PI*np.arange(na)/na)
    return z, (weights*2*r/(1-t)**2*2*PI/na)[:, None]


def pair(q):
    return [float(q.real), float(q.imag)]


def loop(n, mesh):
    nr, na, nv = mesh
    z, da = grid(nr, na)
    total = np.zeros(5, complex)
    by_x = np.zeros((2, 2, 2))
    products, exact = [], []
    for v in 2*PI*np.arange(nv)/nv:
        b = (1+.2*np.cos(v))*np.exp(1j*v)
        db = 1j*b-.2*np.sin(v)*np.exp(1j*v)
        c, d = (.06*np.exp(2j*v), .04) if n == 5 else (0., 0.)
        dc = 2j*c
        # Roots in y=z-c
        coeff = np.zeros(n+1, complex)
        coeff[0] = 1.
        coeff[-3:] = [d, 2*d*c, d*c*c-b]
        products.append(np.prod(np.roots(coeff)))
        exact.append((-1)**n*coeff[-1])
        y = z-c
        q = y**n-b+d*z*z
        qz = n*y**(n-1)+2*d*z
        qv = -dc*n*y**(n-1)-db
        h = -dc*q-y*qv
        hz = -dc*qz-qv+dc*n*(n-1)*y**(n-1)
        t = abs(y)**2+abs(q)**2
        g = 4*abs(q-y*qz)**2/t**2
        p = 4*abs(h)**2/t**2
        r = (np.conj(y)+np.conj(q)*qz)/t
        dp = 8*np.conj(h)*hz/t**2-4*p*r
        total += [np.sum(da*f) for f in (g, p, abs(z)**2*p, z*z*g, z*z*p)]
        for j, gamma in enumerate((1, 1j)):
            x = gamma*z*z
            for i, e in enumerate((1, 1j)):
                by_x[i, j] += [np.sum(-da*(x/e).real*g),
                               np.sum(-da*(z/e).real*(dp*x).real)]
    a, p0, l, gg, gp = total/nv
    k2 = 4*PI*n/p0.real
    L = l.real*k2
    G = 3*gp*k2-gg
    direct = (by_x[:, :, 0]+k2*by_x[:, :, 1])/nv
    values = np.asarray(products)
    turn = np.angle(np.roll(values, -1)/values).sum()/(2*PI)
    return dict(n=n, mesh=list(mesh), A=a.real, k=np.sqrt(k2), L=L, G=pair(G),
                direct=direct.tolist(), wind=turn, product_error=max(abs(values-exact)))


def tail():
    rows = []
    e = np.exp(.37j)
    z = np.exp(2j*PI*np.arange(32)/32)
    for j in (2, 3, 4):
        for mode in ('free', 'cancel') if j > 2 else ('free',):
            a = .3+.7j
            v = np.conj(e)*a/2 if mode == 'cancel' else 0
            s = 2*(z/e).real*a/z**j-2*v/z**(j-1)
            rows.append(dict(j=j, mode=mode, coeff=[pair(np.mean(s*z**m)) for m in range(6)]))
    s = -e*(-2*(.3+.7j)*z**(-3))
    rows.append(dict(j=2, mode='static', coeff=[pair(np.mean(s*z**m)) for m in range(6)]))
    return rows


def operator(mesh):
    z, da = grid(*mesh[:2])
    s = abs(z)**2
    den = (1+s**3)**2+36*s**2
    dlog = (6*s**2*(1+s**3)+72*s)/den
    for m in (1, 2):
        f = -16*m*z**7*(8-s*(dlog+(m+1)/(1+s)))/(den*(1+s)**(m+1))
        yield dict(nr=mesh[0], m=m, M=[pair(np.sum(da*np.conj(z)**j*f)) for j in range(8)])


def compute():
    grids = [(48, 64, 16), (80, 128, 32)]
    return dict(shapes=[loop(n, g) for g in grids for n in (3, 4, 5)],
                tail=tail(), operator=[row for g in grids for row in operator(g)])
