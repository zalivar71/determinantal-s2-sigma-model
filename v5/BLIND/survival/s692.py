from pathlib import Path
import math
import json
import numpy as np

P = Path(__file__).resolve().parents[1]
a, b = .6, .8
kappa = math.sqrt(a*a-.4**2)/b
k = 2*.4/b
PI = math.pi


def encode(data):
    return json.dumps(data, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n'


def F(r):
    return (1+kappa*r)*np.exp(-kappa*r)/r**2


def sphere(R, om, eps):
    x, wt = np.polynomial.legendre.leggauss(12)
    ph = 2*PI*np.arange(32)/32
    x = x[:, None]
    st = np.sqrt(1-x*x)
    weight = wt[:, None]*(2*PI/32)*R**2
    f = eps*F(R)*st*np.cos(ph)
    fp = -eps*F(R)*st*np.sin(ph)
    fr = f*(-2/R-kappa**2*R/(1+kappa*R))
    gt = eps*F(R)*x*np.cos(ph)/R
    gp = fp/(R*st)
    c = np.cos(f)
    # Components in the orthonormal latitude and longitude basis
    V = np.stack([-om*fp, a*c], axis=-1)
    G = np.zeros(f.shape+(2, 3))
    G[..., 0, :] = np.stack([fr, gt, gp], axis=-1)
    C = np.eye(2)+G @ G.swapaxes(-1, -2)
    D = C-V[..., :, None]*V[..., None, :]
    root = np.sqrt(np.linalg.det(D))
    lam = root[..., None, None]*np.linalg.inv(D)
    mom = (lam @ V[..., None])[..., 0]
    h = root+np.sum(V*mom, axis=-1)
    q = c*mom[..., 1]
    w = h-a*q-b
    U = G.swapaxes(-1, -2)@lam @ G
    radial = U[..., 0, 0]+b-root
    angular = -mom[..., 0]*fp
    flux = -fr*(mom[..., 0]-a*c*lam[..., 0, 1])
    trace = np.trace(U, axis1=-2, axis2=-1)+3*(b-root)
    def integ(v):
        return np.sum(weight*v)/eps**2
    return dict(R=R, om=om, eps=eps, pressure=R*integ(radial),
                spin=integ(q-a/b), turn=integ(angular), net=integ(flux),
                harmonic=integ(flux*st**2*np.sin(2*ph))/np.sum(weight*st**4*np.sin(2*ph)**2),
                excess=np.max(trace+w-3*om*angular), root=np.min(root))


def plus(x):
    return np.exp(1j*k*x)*(1+3j/(k*x)-3/(k*x)**2)


def derivative(x):
    return 1j*k*plus(x)+np.exp(1j*k*x)*(-3j/(k*x*x)+6/(k*k*x**3))


def rhs(r):
    return -a*.4/b**2*r*F(r)**2


def integrate(r, n, width):
    t, w = np.polynomial.legendre.leggauss(n)
    return r+width*(t+1)/2, w*width/2


def solve(r, n):
    s, wt = integrate(r, n, 40.)
    m = plus(s).conj()
    # real kernel from the two conjugate solutions
    return tuple(np.sum(-np.imag(d*m)*rhs(s)*wt/k) for d in (plus(r), derivative(r)))


def channel(r, n):
    z, zp = solve(r, n)
    s, wt = integrate(r, 192, 44.)
    test = np.sum(plus(s)*rhs(s)*wt)
    d, dp = plus(r), derivative(r)
    results = []
    for case, (p, q) in enumerate(((0, 0), (1, 0), (1, 1))):
        x, y = z+p*d+q*d.conjugate(), zp+p*dp+q*dp.conjugate()
        results.append([float(abs(d*y-dp*x+test)),
                        float(abs(d.conjugate()*y-dp.conjugate()*x+test.conjugate()))])
    errors = []
    for h in (.002, .001):
        dd = (solve(r+h, n)[0]+solve(r-h, n)[0]-2*z)/h**2
        errors.append(abs((dd+(k*k-6/r**2)*z)/rhs(r)-1))
    return dict(R=r, n=n, z=z, zp=zp, residues=results, errors=errors)


def clock(d, variable):
    x, w = np.polynomial.legendre.leggauss(192)
    t = PI*(x+1)
    nu = 1/d if variable else 1.
    z = t*nu
    c, s = np.cos(z), np.sin(z)
    f = c
    fd = 2/d**3*c
    ft = -nu*s
    ftd = -2/d**3*nu*s
    if variable:
        fd += t/d**2*s
        ftd += s/d**2+t/d**3*c
    ftt = -nu**2*c
    den = np.sum(w*(fd**2+f**2))
    num = np.sum(w*(ftd**2+ftt**2))
    return dict(d=d, variable=variable, ratio=num/den, amplitude=math.exp(-1/d**2)*math.sqrt(num*PI))


def compute():
    return dict(sphere=[sphere(r, om, eps) for r in (.5, 3.) for om in (.4, -.4) for eps in (.002, .001)],
                channel=[channel(r, n) for r in (.5, 3.) for n in (96, 160)],
                clock=[clock(1/n, var) for var in (False, True) for n in (2, 4, 8, 16)])
