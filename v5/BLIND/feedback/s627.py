"""Profile and polynomial source from own 626, for equation (2)."""
from math import sqrt
import numpy as np
def profile(count):
    y, w = np.polynomial.legendre.leggauss(count)
    l, j, v = y+y*y/4, 1+y/2, 1/(1-y*y)
    b = np.exp(1-v)
    L1 = -2*y*v**2
    L2 = -2*v**2-8*y*y*v**3
    L3 = -24*y*v**3-48*y**3*v**4
    a = L1/j+.1j
    da = L2/j**2-.5*L1/j**3
    dda = L3/j**3-1.5*L2/j**4+.75*L1/j**5
    f = b*np.exp(.1j*l)
    return l, w*j, (f, f*a, f*(a*a+da), f*(a**3+3*a*da+dda)), (b, b*a.real)


# Polynomials in z=1/r at fixed s, complex target coordinates.
def plus(*terms):
    out = {}
    for a in terms:
        for i, v in a.items():
            out[i] = out.get(i, 0.)+v
    return out


def times(a, b, inner=False):
    out = {}
    for i, v in a.items():
        for j, w in b.items():
            term = (v.conjugate()*w).real if inner else v*w
            out[i+j] = out.get(i+j, 0.)+term
    return out


def scale(a, k, shift=0):
    return {i+shift: k*v for i, v in a.items()}


def radial(a):
    return {i+1: -i*v for i, v in a.items()}


def source(ff, mu):
    f, p, q, j = ff
    m = sqrt(1-mu**2)
    U, Us, Uss = {1:p, 2:-f}, {1:q, 2:-p}, {1:j, 2:-q}
    Ur = plus(Us, radial(U))
    Urr = plus(Uss, radial(Us), radial(Ur))
    V = plus(Ur, scale(U, -1, 1))
    # Cartesian Hessian evaluated in the local orthonormal radial frame.
    grad = [scale(Us, m), scale(Ur, m), scale(U, mu, 1), scale(U, 1j, 1)]
    H = {(0, 0):scale(Uss, m), (0, 1):scale(plus(Uss, radial(Us)), -m),
         (1, 1):scale(Urr, m), (0, 2):scale(Us, -mu, 1), (0, 3):scale(Us, -1j, 1),
         (1, 2):scale(V, mu, 1), (1, 3):scale(V, 1j, 1),
         (2, 2):scale(V, m, 1), (3, 3):scale(V, m, 1)}
    tr = plus(*(scale(times(v, v, True), (-1 if i == 0 else 1))
                for i, v in enumerate(grad)))
    out = times(scale(U, m), tr)
    for (i, k), term in H.items():
        out = plus(out, scale(times(times(grad[i], grad[k], True), term),
                              -1 if i == k else -2))
    return scale(out, 1/m)


def projections(ff):
    u = source(ff, 0.)
    v = source(ff, sqrt(.5))
    q3 = scale(plus(v, scale(u, -1)), .4)
    q1 = plus(u, q3)
    return {1:q1, 3:q3}

from math import pi
import numpy as np


T = 1.e8
R = 92.
base = .2*np.array([1., -3., 3., -1., 1j, -3j, 3j, -1j])
indices = [0, 1, 2, 4, 5, 6]


def centers(side):
    return 42.+3*np.arange(8)+24*side


def balance(data, degree):
    l, w, (f, fp, fpp, _), _ = data
    mu, wt = np.polynomial.legendre.leggauss(degree)
    mu = mu[:, None, None]
    m = np.sqrt(1-mu**2)
    d = .1*abs(base[:, None])**(1/3)
    def array(side):
        r = centers(side)[:, None]+l
        z = 1/r
        a = d*z*(fp-f*z)
        u = m*a
        ut = -d*z*m*(fpp-fp*z)
        ur = d*z*m*(fpp-2*fp*z+2*f*z*z)
        angular = (mu*a*z, 1j*a*z)
        h = sum(v.real**2 for v in (ur, *angular))-ut.real**2
        k = sum(v.imag**2 for v in (ur, *angular))-ut.imag**2
        g = sum(v.real*v.imag for v in (ur, *angular))-ut.real*ut.imag
        tangent = 1j*u
        unit = 1j*(fp-f*z)/np.maximum(abs(fp-f*z), 1.e-200)
        weights = 2*pi*wt[:, None, None]*w*r*r
        def total(lam):
            # Inverse metric of exp_p plus the signed sum of derivative dyads.
            sinc = np.sinc(lam*abs(u)/pi)
            t = sinc**-2-1
            X = 1+t*unit.real**2+lam**2*h
            Y = 1+t*unit.imag**2+lam**2*k
            Z = t*unit.real*unit.imag+lam**2*g
            det = X*Y-Z*Z
            product = (tangent.real*(Y*ut.real-Z*ut.imag)
                       +tangent.imag*(X*ut.imag-Z*ut.real))
            return -lam**2*np.sum(weights*product*sinc/np.sqrt(det))
        return total
    plus = array(0)(1.)
    minus = array(1)
    lo, hi = .95, 1.05
    left, right = minus(lo)-plus, minus(hi)-plus
    for _ in range(48):
        lam = (lo+hi)/2
        if minus(lam) < plus:
            lo = lam
        else:
            hi = lam
    return dict(N=len(l), polar=degree, left=left, right=right, initial=minus(1.)-plus,
                lam=lam, J=minus(lam)+plus, residual=abs(minus(lam)/plus-1))


def tune(side, a):
    h = centers(side)
    mu = h.mean()
    V = np.array([((h-mu)/3)**j for j in range(3)])
    m = np.array([-1j*a/T**2, -(1+2j*a)/(4*T), -(1+1j*a)/10])
    target = np.array([m[0], (m[1]-mu*m[0])/3, (m[2]-2*mu*m[1]+mu**2*m[0])/9])
    theta = np.zeros(8)
    for _ in range(12):
        gamma = base*np.exp(1j*theta)
        error = V@(base*np.expm1(1j*theta))-target
        deriv = (V*(1j*gamma))[:, indices]
        jac = np.vstack([deriv.real, deriv.imag])
        if max(abs(error)) < 1.e-16:
            break
        theta[indices] -= np.linalg.solve(jac, np.r_[error.real, error.imag])
    cond = np.linalg.norm(np.linalg.inv(jac), np.inf)
    change = abs(gamma[0]*np.expm1(1.e-6j))*T*T
    return (h, gamma, m), dict(side=side, a=a, angle=theta.tolist(),
                              defect=max(abs(error)), inverse=cond,
                              mod=max(abs(abs(gamma)-abs(base))),
                              amplified=abs(np.sum(gamma)-m[0])*T*T, perturb=change)

"""Shifted angular kernels of 626 with both helicities and arbitrary phase moments."""
from math import comb
import numpy as np
def kernel_terms(src, order):
    for j in (1, 3):
        for p in range(4, 12):
            if p not in src[j]:
                continue
            for a in range(j, p-2, 2):
                leg = 1/(a+2) if j == 1 else (5/(a+4)-3/(a+2))/2
                for i in range(order+1):
                    power = a+2*i
                    coef = -2**(p-2)*comb(p-3, a)*leg*comb(p-3+i, i)
                    yield j, p, power, p-1+power, coef






def setup(data):
    l, w, ff, _ = data
    f, p, q, _ = ff
    K = -16/15*np.sum(w*abs(p)**2*q)
    return l, w, projections(ff), K


def harmonic(data, phase, radial, shifted, queries=(1.05, 1.10, 1.15)):
    l, w, src, K = data
    h, gamma, (a, b, c) = phase
    # Prescribed moments for the first three entries. Higher entries use
    # the angles approximating the implicit solution, without cancellation.
    M = [a*T*T+0*l, T*(b+l*a), c+2*l*b+l*l*a]
    for k in range(3, shifted+1):
        M.append(sum(v*((l+x)/T)**k for v, x in zip(gamma, h))*T*T)
    src_int = {(p, j): np.array([np.sum(w*q*x)/K for x in M])
               for j in src for p, q in src[j].items() if p >= 4}
    terms = {}
    for j, p, power, m, coef in kernel_terms(src, radial):
        vals = terms.setdefault((j, m), np.zeros((2, shifted+1), complex))
        vals[0] += coef*(R/T)**(power-1)*T**(4-p)*src_int[p, j]
        if power >= 3:
            vals[1] += coef*(power-1)*(R/T)**(power-3)*T**(4-p)*src_int[p, j]
    result = []
    for tau in queries:
        A, B, H = np.zeros((3, 4), complex)
        for (j, m), values in terms.items():
            for k, (val, deriv) in enumerate(values.T):
                factor = (-1)**k*comb(m+k-1, k)/tau**(m+k)
                A[j] += factor*val
                B[j] -= (m+k)/tau*factor*val
                H[j] += factor*deriv
        result.append((tau, np.array([A, B, H])*K/abs(K)))
    return result


def joint(c, d):
    mu, wt = np.polynomial.legendre.leggauss(6)
    phi = np.arange(8)*np.pi/4
    zeta = np.sqrt(1-mu[:, None]**2)*np.exp(1j*phi)
    def synth(a):
        return zeta*(a[:, 1, None, None]+a[:, 3, None, None]*(5*mu[:, None]**2-1))
    u, v = synth(c), synth(d).conjugate()
    Z, B, H = u+v
    angle = 1j*(u[0]-v[0])
    def avg(a, b):
        return np.sum(wt[:, None]*(a.conjugate()*b).real)/16
    direct = np.array([3*avg(B, Z+(R/T)**2*H), -7.5*avg(angle, H), 7.5*avg(1j*Z, H)])
    def sep(f):
        A, B, H = f
        norms = np.array([0., 2/3, 0., 16/21])
        return (3*np.sum(norms*(B.conjugate()*(A+(R/T)**2*H)).real),
                -7.5*np.sum(norms*(A.conjugate()*H).imag))
    u1, j1 = sep(c)
    u2, j2 = sep(d)
    return direct, max(abs(direct-np.array([u1+u2, j1+j2, j2-j1])))



import numpy as np


def G(t):
    return (t-1)**2/t**12


def H(t):
    return 72*(1+3*(t-1))/t**13


def retest(data):
    q = -(H(1.15)-H(1.05))/(T*(G(1.15)-G(1.05)))
    queries = [1.05, 1.1, 1.15]
    weights = []
    for n in (8, 16):
        z, w = np.polynomial.legendre.leggauss(n)
        queries.extend(1.1+.05*z)
        weights.append(.05*w)
    def evaluate(a):
        u, d0 = tune(0, (1-a)/2)
        v, d1 = tune(1, (1+a)/2)
        first = harmonic(data, u, 4, 10, queries)
        second = harmonic(data, v, 4, 10, queries)
        rows = []
        flows = []
        for (t, p), (_, m) in zip(first, second):
            (de, dj, dq), mismatch = joint(p, m)
            s = t-1
            pred = a*2*s*(1-5*s)/t**13+72*(3*t-13*(1+3*s))/(T*t**14)
            rows.append(dict(tau=t, dE=de, dJ=dj, dQ=dq, prediction=pred,
                             gap=abs(dq-pred), direct=mismatch))
            flows.append(dq)
        return dict(q=a, rows=rows[:3], phases=[d0, d1],
                    net8=np.dot(weights[0], flows[3:11]), net16=np.dot(weights[1], flows[11:]))
    return dict(nominal=evaluate(0.), shifted=evaluate(q))


from copy import deepcopy





def compute():
    cases = [(1., .5), (1., -.5), (-1., .5), (-1., -.5), (1., 0.), (0., 1.)]
    phases = {}
    diagnostics = []
    for j, q in cases:
        for side, a in enumerate(((j-q)/2, (j+q)/2)):
            if (side, a) not in phases:
                phases[side, a], row = tune(side, a)
                diagnostics.append(row)
    def flows(data, n, k):
        fields = {key:harmonic(data, vals, n, k) for key, vals in phases.items()}
        out = []
        for j, q in cases:
            a, b = (j-q)/2, (j+q)/2
            for (tau, plus), (_, minus) in zip(fields[0, a], fields[1, b]):
                (de, dj, dq), mismatch = joint(plus, minus)
                s = tau-1
                g = s*s/tau**12
                dg = 2*s*(1-5*s)/tau**13
                e = dg*(2+(a*a+b*b)*s*s)+g*2*s*(a*a+b*b)
                gap = max(abs(de-e), abs(dj-j*dg), abs(dq-q*dg))
                out.append(dict(j=j, q=q, tau=tau, dE=de, dJ=dj, dQ=dq, E0=e,
                                J0=j*dg, Q0=q*dg, gap=gap, direct=mismatch))
        return out
    grids = []
    for n, degree in ((64, 8), (128, 12), (256, 16)):
        raw = profile(n)
        row = balance(raw, degree)
        data = setup(raw)
        row['surface'] = flows(data, 4, 10)
        grids.append(row)
    return dict(silence=retest(data), grids=grids, phases=diagnostics, short=flows(data, 2, 6))


def audit(d):
    def need(ok, what):
        if not ok:
            raise ValueError(what)
    a, b = d['grids'][-2:]
    need(abs(a['lam']-b['lam']) < 1.e-8 and abs(a['J']/b['J']-1) < 1.e-6, 'price')
    for s in (a, b):
        need(s['left'] < 0 < s['right'] and s['residual'] < 1.e-11, 'charge')
    for p in d['phases']:
        need(p['defect'] < 1.e-12 and p['inverse'] < 1.e5, 'phase')
        need(p['mod'] < 1.e-12 and p['perturb'] > 1., 'modulus')
    rows = b['surface']
    def error(ref):
        need(len(ref) == len(rows) == 18, 'size')
        return max(abs(r[k]-s[k]) for r, s in zip(rows, ref) for k in ('dE', 'dJ', 'dQ'))
    sampling, trunc = error(a['surface']), error(d['short'])
    direct = max(s['direct'] for s in rows)
    need(max(sampling, trunc, direct) < 1.e-7, 'surface')
    for s in rows:
        need(s['dE'] > 0 and s['gap'] < 1.e-3, 'work or limit')
        for k in 'jq':
            need(s[k] == 0 or s[k]*s['d'+k.upper()] > 0, 'direction')
    shift = d['silence']['shifted']
    original = d['silence']['nominal']
    for case in (shift, original):
        for p in case['phases']:
            need(p['defect'] < 1.e-12 and p['inverse'] < 1.e5 and p['mod'] < 1.e-12, 'second phase')
    for s, sign in zip(shift['rows'], (-1, 1, -1), strict=True):
        need(s['dE'] > 0 and s['dJ'] > 0 and s['dQ']*sign > 0, 'residual sign')
        need(s['gap'] < 1.e-8 and s['direct'] < 1.e-7, 'residual size')
    need(abs(shift['net8']-shift['net16']) < 1.e-10 and abs(shift['net16']) < 1.e-9, 'net')
    need(abs(shift['net16'])*100 < abs(original['net16']), 'reduction')
    return dict(sampling=sampling, trunc=trunc, direct=direct,
                limit=max(s['gap'] for s in rows),
                max_defect=max(p['defect'] for p in d['phases']),
                max_fp64=max(p['amplified'] for p in d['phases']))


def mutations(d):
    for i in range(4):
        b = deepcopy(d)
        last = b['grids'][-1]
        if i == 0:
            last['residual'] = 1.
        elif i == 1:
            b['phases'][0]['defect'] = 1.
        elif i == 2:
            s = last['surface'][0]
            s['dQ'], s['dJ'] = s['dJ'], s['dQ']
        else:
            last['surface'][0]['dE'] *= -1
        yield b
