from math import sqrt
import numpy as np


centers = (42., 45., 48.)
R = 52.


def weights(T, eta):
    a, b, c = moments(T, eta)
    result = []
    for h in centers:
        j, k = [v for v in centers if v != h]
        result.append((c-(j+k)*b+j*k*a)/((h-j)*(h-k)))
    return result


def moments(T, eta):
    return -1j*eta/T**2, -(1+2j*eta)/(4*T), -(1+1j*eta)/10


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


def launch(count, eta, speed):
    l, _, ff, _ = profile(count)
    use = abs(ff[0]) > 1.e-25
    f, p, q = (a[use] for a in ff[:3])
    vec = lambda a: np.stack([a.real, a.imag], axis=-1)
    rows, determinants = [], []
    mismatch, ratio_error = 0., 0.
    for h, gamma in zip(centers, weights(1.e7, eta)):
        d = gamma/abs(gamma)**(2/3)
        r = l[use]+h
        z = 1/r
        A = p-z*f
        P = q-z*p
        Q = q-2*z*p+2*z*z*f
        for mu in (0., .6, .99):
            m = sqrt(1-mu**2)
            coef = .1*d*m*z
            u = coef*A
            velocity = -coef*P
            reverse = (speed*velocity-velocity)/(-2*velocity)
            ratio_error = max(ratio_error, np.max(abs(reverse-(1-speed)/2)))
            # Rows of du in t,r,theta,phi orthonormal directions.
            W = vec(np.stack([speed*velocity, coef*Q, .1*d*mu*z*z*A, 1j*u*z/m], axis=1))
            length = abs(u)
            o = vec(u/length)
            tangent = np.stack([-o[:, 1], o[:, 0]], axis=1)
            radial = np.concatenate([-np.sin(length)[:, None], np.cos(length)[:, None]*o], axis=1)
            azimuth = np.concatenate([np.zeros((len(u), 1)), tangent], axis=1)
            jac = (o[:, :, None]*radial[:, None, :]
                   +np.sinc(length/np.pi)[:, None, None]*tangent[:, :, None]*azimuth[:, None, :])
            dn = W @ jac
            trans = lambda a: a.swapaxes(-1, -2)
            metric = np.diag([-1., 1., 1., 1.])
            g = metric+dn@trans(dn)
            D = -np.linalg.det(g)
            root = np.sqrt(D)[:, None, None]
            determinants.append(np.min(D))
            current = -root*(np.linalg.inv(g)@dn)
            def read(c, dx):
                inner = lambda x, y: np.sum(x*y, axis=1)
                return np.stack([-inner(c[:, 0], dx[:, 1])/abs(coef*P)**2,
                                 -inner(c[:, 0], dx[:, 3])*r*m/abs(u)**2,
                                 -inner(c[:, 1], dx[:, 3])*r*m/abs(u)**2])
            one = read(current, dn)
            M = root*np.linalg.inv(np.linalg.inv(jac@trans(jac))+trans(W)@metric@W)
            two = read(-metric@W@M, W)
            mismatch = max(mismatch, np.max(abs(one/two-1)))
            rows.append(one)
    return np.hstack(rows), min(determinants), mismatch, ratio_error


def start(count, speed):
    a, d, g, err = launch(count, 1, speed)
    b, d2, g2, err2 = launch(count, -1, speed)
    S, J, flux = np.minimum(a.min(axis=1), b.min(axis=1))
    return dict(speed=speed, nodes=a.shape[1], D=min(d, d2), S=S, J=J, flux=flux,
                metric=max(g, g2), mirror=np.max(abs(a/b-1)), reversed=(1-speed)/2,
                ratio_error=max(err, err2))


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




def finite_time(data, rows):
    l, w, src, K = data
    p = (16/3)*(w*(l*src[1][4]-src[1][5])).sum()
    def jet(c, t):
        return [sum(z/t**j for j, z in c.items()),
                sum(-j*z/t**(j+1) for j, z in c.items()),
                sum(j*(j+1)*z/t**(j+2) for j, z in c.items())]
    reports = []
    for r in rows:
        t, T, i = r['tau'], r['T'], 1j*r['eta']
        a, b, d = -i, -(1+2*i)/4, -(1+i)/10
        x, y, z = jet({4:a, 5:-4*b, 6:10*d}, t)
        u, v, w2 = jet({5:p/K*a, 6:-5*p/K*b, 7:15*p/K*d-20*sum(centers)*d}, t)
        work = r['E_lim']+2*(u.conjugate()*y+x.conjugate()*v).real/T
        angular = r['J_lim']-(u.conjugate()*z+x.conjugate()*w2).imag/T
        reports.append(dict(T=T, tau=t, eta=r['eta'], E1=work, J1=angular,
                            errE=abs(work-r['dE']), errJ=abs(angular-r['dJ'])))
    return dict(Pr=p.real, Pi=p.imag, rows=reports)

from copy import deepcopy

from math import comb, pi
import numpy as np



def integrals(count):
    l, w, ff, (b, p) = profile(count)
    src = projections(ff)
    f, a, g, _ = ff
    K = -16/15*np.sum(w*abs(a)**2*g)
    by_parts = -16/15*np.sum(w*np.exp(.1j*l)*(1j/6*p**3-.03*b*p**2-2.e-4/3*b**3))
    from_source = -4/3*np.sum(w*src[1][4])
    row = dict(N=count, Re=K.real, Im=K.imag, parts=abs(by_parts/K-1),
               source=abs(from_source/K-1), E=8*pi/3*np.sum(w*abs(g)**2),
               J=8*pi/3*np.sum(w*(a.conjugate()*g).imag))
    return row, (l, w, src, K)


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


def surface(data, T, eta, radial, shifted):
    l, w, src, K = data
    # T² times shifted moments, avoiding cancellation of the first three.
    a, b, c = moments(T, eta)
    M = [a*T*T+0*l, T*(b+l*a), c+2*l*b+l*l*a]
    for k in range(3, shifted+1):
        M.append(sum(v*((l+h)/T)**k for v, h in zip(weights(T, eta), centers))*T*T)
    src_int = {(p, j): np.array([np.sum(w*q*x)/K for x in M])
               for j in src for p, q in src[j].items() if p >= 4}
    terms = {}
    for j, p, power, m, coef in kernel_terms(src, radial):
        vals = terms.setdefault((j, m), np.zeros((2, shifted+1), complex))
        vals[0] += coef*(R/T)**(power-1)*T**(4-p)*src_int[p, j]
        if power >= 3:
            vals[1] += coef*(power-1)*(R/T)**(power-3)*T**(4-p)*src_int[p, j]
    for tau in (1.05, 1.10, 1.15):
        A, B, H = np.zeros((3, 4), complex)
        for (j, m), values in terms.items():
            for k, (val, deriv) in enumerate(values.T):
                factor = (-1)**k*comb(m+k-1, k)/tau**(m+k)
                A[j] += factor*val
                B[j] -= (m+k)/tau*factor*val
                H[j] += factor*deriv
        norms = np.array([0., 2/3, 0., 16/21])
        dE = 3*np.sum(norms*(B.conjugate()*(A+(R/T)**2*H)).real)
        dJ = -7.5*np.sum(norms*(A.conjugate()*H).imag)
        s = tau-1
        limit = 2*s*(1-5*s)/tau**13
        pred = limit*(1+s*s)+2*s**3/tau**12
        yield dict(T=T, eta=eta, tau=tau, dE=dE, dJ=dJ, E_lim=pred, J_lim=eta*limit,
                   gap=max(abs(dE-pred), abs(dJ-eta*limit)),
                   A1r=A[1].real, A1i=A[1].imag, A3=abs(A[3]), H1r=H[1].real, H1i=H[1].imag)


def compute():
    grids = []
    for count in (64, 128, 256):
        row, data = integrals(count)
        row['surface'] = [r for t in (1.e6, 1.e7) for eta in (1, -1)
                          for r in surface(data, t, eta, 4, 10)]
        grids.append(row)
    short = [r for t in (1.e6, 1.e7) for eta in (1, -1) for r in surface(data, t, eta, 2, 6)]
    tau = 1.1
    return dict(correction=finite_time(data, grids[-1]["surface"]), grids=grids, short=short, launch=[start(256, speed) for speed in (1., .8)],
                alone=dict(tau=tau, dE=-8/tau**9, dJ=0.),
                inputs=[dict(T=t, eta=eta, h=h, dr=d.real, di=d.imag)
                        for t in (1.e6, 1.e7) for eta in (1, -1)
                        for h, v in zip(centers, weights(t, eta)) for d in [v/abs(v)**(2/3)]])


def audit(d):
    def need(ok, what):
        if not ok:
            raise ValueError(what)
    g = d['grids']
    need([z['N'] for z in g] == [64, 128, 256], 'grids')
    a, b = g[-2:]
    K = lambda s: complex(s['Re'], s['Im'])
    grid = max(abs(K(a)/K(b)-1), abs(a['E']/b['E']-1), abs(a['J']/b['J']-1))
    need(grid < 1.e-6 and b['Im'] < 0 and min(b['E'], b['J']) > 0, 'K or price')
    need(max(b['parts'], b['source']) < 1.e-6, 'source')
    for s in d['launch']:
        need(min(s[k] for k in ('S','J','flux','D')) > 0, 'start')
        need(max(s['metric'], s['mirror']) < 1.e-8 and s['ratio_error'] < 1.e-12, 'exact')
    need(abs(d['launch'][1]['reversed']-.1) < 1.e-12, 'inward')
    rows = b['surface']
    def error(ref):
        need(len(ref) == len(rows) == 12, 'size')
        return max(abs(r[k]-s[k]) for r, s in zip(rows, ref) for k in ('dE', 'dJ'))
    sampling, trunc = error(a['surface']), error(d['short'])
    need(max(sampling, trunc) < 1.e-7, 'surface convergence')
    for s in rows:
        if s['T'] == 1.e7:
            need(s['dE'] > 0 and s['eta']*s['dJ'] > 0, 'sign')
    need(d['alone']['dE'] < 0 and d['alone']['dJ'] == 0, 'alone')
    failed = sum(r['gap'] >= 3.e-4 for r in rows if r['T'] == 1.e7)
    need(failed > 0, 'preserve first failure')
    errors = []
    for a0, b0 in zip(rows, d['correction']['rows'], strict=True):
        err = max(abs(a0['dE']-b0['E1']), abs(a0['dJ']-b0['J1']))
        need(err < (1.e-6 if a0['T'] == 1.e7 else 1.e-4), 'finite time')
        errors.append(err)
    return dict(first_failed=failed, corrected=max(errors[6:]), earlier=max(errors[:6]), grid=grid, sampling=sampling, trunc=trunc,
                late=max(s['gap'] for s in rows if s['T'] == 1.e7))


def mutations(d):
    altered = deepcopy(d)
    altered['correction']['rows'][6]['J1'] *= -1
    yield altered
    for i in range(4):
        b = deepcopy(d)
        last = b['grids'][-1]
        if i == 0:
            b['launch'][0]['flux'] *= -1
        elif i == 1:
            last['Im'] *= -1
        else:
            last['surface'][-1][('dE', 'dJ')[i-2]] *= -1
        yield b
