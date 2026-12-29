from pathlib import Path
import math
import json
import numpy as np

P = Path(__file__).resolve().parents[1]
PI = np.pi


def encode(data):
    return json.dumps(data, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n'


def cross(eps, a, mesh):
    nr, na, nv = mesh
    t, wt = np.polynomial.legendre.leggauss(nr)
    r = eps*(1+t)/(1-t)
    z0 = r[:, None]*np.exp(2j*PI*(np.arange(na)+.5)/na)
    da = (wt*2*eps*r/(1-t)**2*2*PI/na)[:, None]
    total = np.zeros(6, complex)
    for v in PI*(np.arange(nv)+.5)/nv:
        d = np.exp(1j*v)
        b = d*d
        poles = (a, -a, d, -d)
        for q in poles:
            z = z0+q
            den = sum(abs(z-l)**(-6) for l in poles)
            weight = da*abs(z0)**(-6)/den/(4*PI*nv)
            f, h = z*z-a*a, z*z-b
            w = eps*z/(f*h)
            wz = eps/(f*h)-2*z*w*(1/f+1/h)
            wv = 2j*b*w/h
            H = eps/(2*(a*a-b))*((z-a)**(-2)+(z+a)**(-2))
            Hv = 2j*b*H/(a*a-b)
            t0 = 1+abs(w)**2
            g = 4*abs(wz)**2/t0**2
            p = 4*abs(wv)**2/t0**2
            dp = 8*(wv.conjugate()*Hv).real/t0**2-4*p*(w.conjugate()*H).real/t0
            total += [np.sum(weight*val) for val in (g, p, z*z*g, z*z*p, abs(z)**2*p, z.real*dp)]
    A, P0, Gg, Gp, L, correction = total
    k2 = 4/P0.real
    gap = 3*k2*Gp-Gg+2*k2*L
    return dict(eps=eps, a=a, mesh=list(mesh), area=A.real, k2=k2,
                gap=gap.real, im=gap.imag, branch=1-k2*correction.real/2)


def flow(n):
    l = 2*PI*np.arange(64)/64
    v0 = (2*np.cos(l)+1j*np.sin(l))/math.sqrt(2.5)
    ts = PI-2*math.atan(v0[0].real)
    t = ts/2
    c, s = math.cos(t/2), math.sin(t/2)
    ref = (v0*c+s)/(c-v0*s)
    jac = abs(c-v0*s)**2
    value = np.stack((v0, v0*0))
    def rhs(y):
        return np.stack(((1+y[0]**2)/2, -y[0].real))
    h = t/n
    for _ in range(n):
        k1 = rhs(value)
        k2 = rhs(value+h*k1/2)
        k3 = rhs(value+h*k2/2)
        k4 = rhs(value+h*k3)
        value += h*(k1+2*k2+2*k3+k4)/6
    x, nu, shift = np.cos(l), -.35, .43
    vp = np.roll(v0, -1)-v0
    base = 2*(nu-x)*vp-1-v0**2
    same = 2*((nu-shift)-(x-shift))*vp-1-v0**2
    wrong = 2*(nu-(x-shift))*vp-1-v0**2
    c1, s1 = math.cos(ts/2), math.sin(ts/2)
    c2, s2 = math.cos(PI), math.sin(PI)
    return dict(steps=n, star=ts, v_error=max(abs(value[0]-ref)),
                j_error=max(abs(np.exp(value[1])-jac)), mean_j=np.mean(jac),
                closure=abs(np.mean(jac*ref)), same=max(abs(base-same)), wrong=max(abs(base-wrong)),
                min_j=min(abs(c1-v0*s1)**2), formal=max(abs((v0*c2+s2)/(c2-v0*s2)-v0)))


def cusp():
    nodes, weights = np.polynomial.legendre.leggauss(48)
    for h in (.1, .01, .001, .0001):
        # theta = exp(x), positive half and its reflection
        a, b = math.log(h), math.log(PI)
        theta = np.exp((a+b)/2+(b-a)*nodes/2)
        weight = (b-a)*weights*theta*2*np.sin(theta/2)**2
        v = 1/np.tan(theta/2)
        yield dict(cut=h, E2=np.sum(weight*v**2), E3=np.sum(weight*v**3))


def compute():
    return dict(cross=[cross(eps, a, mesh) for mesh in [(48, 32, 12), (80, 64, 24)]
                       for eps in (.08, .04) for a in (1.8, 2., 2.2)],
                flow=[flow(n) for n in (16, 32)], cusp=list(cusp()))
