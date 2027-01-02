from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial import polynomial as poly

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, sort_keys=True, allow_nan=False, indent=2) + '\n'


def bump(x):
    d = 1 - x*x
    b = np.exp(-x*x/d)
    a = -2*x/d**2
    b2 = -2/d**2 - 8*x*x/d**3
    b3 = -24*x/d**3 - 48*x**3/d**4
    return b, b*a, b*(a*a+b2), b*(a**3+3*a*b2+b3)


def series(g, a, b, c):
    # ascending powers of y = 1/r
    mul = poly.polymul
    add = poly.polyadd

    def op(z):
        return np.r_[0., 0., .5*poly.polyder(z)]
    h = np.array([0., b, -3*a, 3*g])
    ht = np.array([0., c, -3*b, 3*a])
    hr = add(ht, -2*op(h))
    A = add(mul(poly.polysub(hr, ht), add(hr, ht)), np.r_[0., 0., 3*mul(h, h)])
    L = add(-mul(A, hr), op(mul(A, add(hr, ht))[1:]))
    return op(L)


def compute_data(n=768):
    x = (2*np.arange(n)+1)/n-1
    _, f, fp, fpp = bump(x)
    w = .195
    fp, fpp = fp/w, fpp/w**2
    u0 = -2.76+w*x
    u1 = -2.24+w*x
    pts = [np.linspace(6.09, 6.27, 4), np.linspace(6.68, 6.89, 4)]
    raw, reduced = [], []
    for u, vs in zip([u0, u1], pts):
        for v in vs:
            y = 2/(v-u)
            raw.append(-.25*2*w*np.mean(fpp*y**4+6*fp*y**5+6*f*y**6))
            reduced.append(2*w*np.mean(f*y**6))
    z, weight = np.polynomial.legendre.leggauss(9)
    P = (3*z*z-1)/2
    ang = 2*np.pi*np.array([weight @ P**3, weight @ (P*(1-z*z)*9*z*z)])
    scale = .43
    v = 6.5+scale*x
    G, a, b, c = [val/scale**i for i, val in enumerate(bump(x))]
    k = np.zeros_like(u0)
    direct, lead = 0., 0.
    for V, g, q, j, l in zip(v, G, a, b, c):
        r = (V-u0)/2
        t = series(g, q, j, l)
        if len(t) > 5:
            lead += t[5]
        k += poly.polyval(1/r, t)
        # Differentiate at fixed shifted argument by a complex increment.
        step = 1.e-18
        R = r-.5j*step
        h = j/R-3*q/R**2+3*g/R**3
        ht = l/R-3*j/R**2+3*q/R**3
        hr = ht-j/R**2+6*q/R**3-9*g/R**4
        A = ang[0]*(hr**2-ht**2)+ang[1]*h**2/R**2
        direct += np.mean((R**2*A*((-fp/R-f/R**2)*hr-fp/R*ht)).imag)/step
    direct *= (2*w)*(2*scale/n)/4
    factor = 2*np.pi/35*2*scale/n
    k *= factor
    exact = 2*w*np.mean(f*k)
    # Approximation by the first resolved component on its support.
    basis = np.array([np.ones(n)]+[(2/(v0-u0))**6 for v0 in pts[0]]).T
    coef = np.linalg.lstsq(basis, k, rcond=1.e-14)[0]
    prediction = coef[1:] @ raw[:4]
    gain = sum(abs(coef[1:]))
    amplification = gain*max(abs(a0-b0) for a0,b0 in zip(raw[:4], reduced[:4]))
    grid_bound = np.max(abs(k-basis @ coef))*2*w*np.mean(abs(f))
    # A two-sample example. Each column is a derivative of a separate bump.
    mat = []
    for mid in [-2.88, -2.5, -2.12]:
        u = mid+.09*x
        row = [np.mean(f*(2/(v0-u))**6) for v0 in [6.09, 6.27]]
        response = 0.
        for V, g, q, j, l in zip(v, G, a, b, c):
            response += np.mean(f*poly.polyval(2/(V-u), series(g, q, j, l)))
        mat.append(row+[response*factor])
    mat = np.array(mat).T
    mat /= np.linalg.norm(mat, axis=1)[:, None]
    null = np.cross(mat[0], mat[1])
    null /= np.linalg.norm(null)
    contrast = mat @ null
    return dict(plateau=list(map(float, raw)),
                integration=[float(np.max(np.abs(np.subtract(raw, reduced)))/max(map(abs, reduced)))],
                angular=list(map(float, ang)),
                lead=[float(lead*factor), float(-8*factor*sum(b*c*c))],
                response=list(map(float, [direct, exact, 2*w*np.mean(-f*k)])),
                estimate=list(map(float, [prediction, abs(exact-prediction), grid_bound, gain, amplification])),
                null=list(map(float, contrast)))

replay_data = compute_data
