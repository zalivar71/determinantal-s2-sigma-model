from copy import deepcopy
from math import pi, sin, cos, sqrt
import numpy as np


T = 1.e4
L = 4*T
R = 2*L
eta = np.diag([-1., 1., 1., 1.])
J = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 0.]])


def gauss(n, low, high):
    q, w = np.polynomial.legendre.leggauss(n)
    return (low+high)/2+(high-low)/2*q, w*(high-low)/2


def bound(n, delta):
    om = 2*pi*abs(n)/T
    b1 = 2*om+4/L
    b2 = 2*om**2+8*om/L+10/L**2
    a = 4*R*b1*b2/(1-b1**2)+b1**2/2
    d = 4*b1**2/(1-b1**2)
    return dict(n=n, delta=delta, b1=b1, d=d, first=.5-delta-a,
                b_min=(1-d)**2-(delta*T/(2*R)+d)**2-b1**2*(4+d)**2,
                edge=(delta*T/(2*R)-d if delta else 0.))


def rotation(theta):
    return np.array([[cos(theta), -sin(theta), 0.],
                     [sin(theta), cos(theta), 0.], [0., 0., 1.]])


def jet(n, time, x, y, z):
    # time in T, spatial coordinates in L. Derivatives in original units.
    om = 2*pi*n/T
    rot = rotation(om*(T*time-L*z))
    d = 1+x*x+y*y
    N = rot @ np.array([d-2, 2*y, 2*x])/d
    D = np.zeros((4, 3))
    D[0] = om*J @ N
    D[3] = -D[0]
    D[1] = (rot @ np.array([2*x, 0., 2.])-2*x*N)/(d*L)
    D[2] = (rot @ np.array([2*y, 2., 0.])-2*y*N)/(d*L)
    H = np.zeros((4, 4, 3))
    for k in range(4):
        H[0, k] = H[k, 0] = om*J @ D[k]
        H[3, k] = H[k, 3] = -H[0, k]
    for i, u in enumerate((x, y), 1):
        for j, v in enumerate((x, y), 1):
            H[i, j] = (2*(i == j)*(rot[:, 0]-N)/L-2*u*D[j]-2*v*D[i])/(L*d)
    return N, D, H


def mechanics(n, position):
    t, x, y, z = position
    N, D, H = jet(n, t, x, y, z)
    G = D @ D.T
    g = eta+G
    inv = np.linalg.inv(g)
    root = sqrt(-np.linalg.det(g))
    full = eta-root*inv
    C = eta-full
    rec = sqrt(-np.linalg.det(C))*np.linalg.inv(C)-eta
    momentum = -root*inv[0]@D
    work = momentum @ D[0]+root-1
    equation = np.einsum('ij,ijk->k', inv, H+G[:, :, None]*N)
    f = 4/L**2/(1+x*x+y*y)**2
    return dict(n=n, point='wall' if z == 2 else 'inside',
                field=T**2*np.linalg.norm(equation), det=abs(root**2-(1+f)**2),
                pi=T*np.linalg.norm(momentum-D[0]), work=T**2*abs(work-f-G[0, 0]),
                gram=T*T*np.max(abs(rec-G)), turns=-T*rec[0, 2]/(pi*L*rec[2, 2]))


def area(n, count, time):
    x, w = gauss(count, -1, 1)
    def density(u, wall):
        z = sqrt(4-u*u) if wall else 0.
        dz = -u/z if wall else 0.
        N, D, _ = jet(n, time, u, 0., z)
        return N @ np.cross(T*D[0], L*(D[1]+dz*D[3]))/(4*pi)
    read = lambda wall: np.dot(w, [density(u, wall) for u in x])
    return dict(n=n, N=count, time=time, chord=read(False), arc=read(True))


def parts(count, delta):
    period = 1/8
    lam = 1.3
    r, wr = gauss(count, 0., 1.)
    t, wt = gauss(count, 0., period)
    s = t[:, None]-period/2
    freq = pi/period if delta else 2*pi/period
    f = np.sin(freq*t[:, None]) if delta else np.cos(freq*t[:, None])
    ft = freq*(np.cos(freq*t[:, None]) if delta else -np.sin(freq*t[:, None]))
    g = (1-r*r)**3
    gr = -6*r*(1-r*r)**2
    lap = -18*(1-r*r)**2+24*r*r*(1-r*r)
    v, vr, vt = f*g, f*gr, ft*g
    b = r*r+4-delta**2*s*s
    # Terms constant and linear in cos(angle to x0).
    A0 = freq**2*v+f*lap+lam**2*b*v
    A1 = -4*lam**2*r*v
    B0 = -2*lam*(delta*s*vt+r*vr)-lam*(3+delta)*v
    B1 = 4*lam*vr
    integrate = lambda a: 4*pi*np.sum(wt[:, None]*wr*r*r*a)
    direct = 2*integrate(A0*B0+A1*B1/3)
    bulk = 4*lam*integrate(vr**2-delta*vt**2+lam**2*(r*r+4-delta**3*s*s)*v*v)
    cap = 2*lam*delta*period*freq**2*4*pi*np.dot(wr, r*r*g**2)
    return dict(N=count, delta=delta, direct=direct, bulk=bulk, cap=cap,
                error=abs(direct-bulk-cap)/max(1., abs(bulk+cap)),
                omitted=abs(direct-bulk)/max(1., abs(bulk+cap)))


def frame(m, s):
    r = 1/m
    a = np.array([sqrt(1-r*r), 0., r])
    b = np.array([0., 1., 0.])
    c = np.cross(b, a)
    n = sqrt(1-r*r)*a+r*(c*cos(m*s)+b*sin(m*s))
    p = -c*sin(m*s)+b*cos(m*s)
    return np.column_stack((n, p, np.cross(n, p)))


def multiply(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:], a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def lift(m, count):
    q = np.array([1., 0., 0., 0.])
    ref = frame(m, 0.)
    speed = gap = 0.
    for k in range(count):
        new = frame(m, 2*pi*(k+1)/count)
        speed = max(speed, abs(new[:, 1]@new[:, 1]-1))
        grad = np.outer([1., 0., 0., -1.], new[:, 1]*2*pi/T)
        g = eta+grad @ grad.T
        mech = eta-sqrt(-np.linalg.det(g))*np.linalg.inv(g)
        expected = np.outer([1., 0., 0., 1.], [1., 0., 0., 1.])*(2*pi/T)**2
        gap = max(gap, np.max(abs(mech-expected)))
        a = new @ ref.T
        scalar = sqrt(1+np.trace(a))/2
        v = (a-a.T)/(4*scalar)
        q = multiply(np.array([scalar, v[2, 1], v[0, 2], v[1, 0]]), q)
        ref = new
    return dict(m=m, N=count, sign=q[0], vector=np.linalg.norm(q[1:]),
                speed=speed, mechanical=gap)


def cover(mult, n):
    h, w = gauss(16, -1., 1.)
    d = 3*mult
    integral = d*n*np.dot(w, 1-h)/2
    return dict(mult=mult, n=n, d=d, spin=d*n % 2, integral=integral,
                residue=d*n % (2*d))


def compute():
    turns = (1, -1, 2)
    return dict(bounds=[bound(n, d) for n in turns for d in (0., .25)],
                jets=[mechanics(n, p) for n in turns for p in ((.17, .35, -.22, .4), (.31, 0., 0., 2.))],
                area=[area(n, k, f) for n in turns for f in (.17, .31) for k in (16, 32, 64)],
                parts=[parts(k, d) for d in (0., .25) for k in (12, 24, 48)],
                lifts=[lift(m, k) for m in (1, 2) for k in (32, 64, 128)],
                difference=np.linalg.norm(frame(1, pi)[:, 0]-frame(2, pi)[:, 0]),
                cover=[cover(m, n) for m in (1, 2) for n in turns])


def audit(d):
    def need(ok, what):
        if not ok:
            raise ValueError(what)
    for r in d['bounds']:
        need(r['b1'] < 1 and r['d'] < 1 and min(r['first'], r['b_min']) > 0, 'weight')
        need(not r['delta'] or r['edge'] > 0, 'time')
    for r in d['jets']:
        need(max(r[k] for k in ('field', 'pi', 'work', 'gram')) < 1.e-6 and r['det'] < 1.e-12, 'jet')
        if r['point'] == 'wall':
            need(abs(r['turns']-r['n']) < 1.e-6, 'sign')
    sampling = 0.
    for i, r in enumerate(d['area']):
        if r['N'] == 64:
            for k in ('arc', 'chord'):
                sampling = max(sampling, abs(r[k]-r['n']), abs(r[k]-d['area'][i-1][k]))
    need(sampling < 1.e-9, 'area')
    for i, r in enumerate(d['parts']):
        if r['N'] == 48:
            need(r['error'] < 1.e-9 and abs(r['direct']-d['parts'][i-1]['direct']) <
                 1.e-9*max(1., abs(r['direct'])), 'identity')
            if r['delta']:
                need(r['omitted'] > 1.e-5, 'cap')
    need(d['difference'] > .1, 'curves')
    for r in d['lifts']:
        need(max(abs(r['sign']-(-1)**r['m']), r['vector'], r['speed'], r['mechanical']) < 1.e-10, 'lift')
    for r in d['cover']:
        need(r['spin'] == r['d']*r['n'] % 2 and r['residue'] == (r['n'] % 2)*r['d']
             and abs(r['integral']-r['n']*r['d']) < 1.e-12, 'cover')
    return dict(sampling=sampling, midpoint=d['difference'],
                smallest=min(r['first'] for r in d['bounds']))


def mutations(d):
    for i in range(4):
        x = deepcopy(d)
        if i == 0:
            x['parts'][-1]['direct'] = x['parts'][-1]['bulk']
            x['parts'][-1]['error'] = x['parts'][-1]['omitted']
        elif i == 1:
            x['jets'][1]['turns'] *= -1
        elif i == 2:
            x['lifts'][0]['sign'] *= -1
        else:
            x['cover'][3]['residue'] = 0
        yield x
