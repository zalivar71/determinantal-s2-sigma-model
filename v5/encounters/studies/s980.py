from pathlib import Path
from math import pi
import json
import numpy as np

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, sort_keys=True, indent=2, allow_nan=False)+'\n'


def product(X, Y):
    a,b,h = X
    c,d,k = Y
    return (a+c,b+d,h+k-a*d+b*c)


def inverse(X):
    return tuple(-i for i in X)


def path(parts):
    # Each entry (a,b,m) has outward slope (a,b+m), return slope (0,m).
    return [(sense, j, k) for a,b,m in parts
            for sense,j,k in [(1,a,b+m),(-1,0,m)]]


def areas(parts):
    # Integrate -A wedge f by the trapezoid rule in the height variable.
    A = B = h = 0
    for sign, j, k in path(parts):
        C,D = A+sign*j, B+sign*k
        h += sign*((B+D)*j-(A+C)*k)//2
        A,B = C,D
    return A,B,h


def qmul(P,Q):
    a,b,c,d = P
    w,x,y,z = Q
    return np.array([a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
                     a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w])


def spectrum(parts, s, n=13):
    y,z = np.mgrid[:n,:n]*(2*pi/n)
    one = np.ones_like(y)
    q = np.array([one,0*one,0*one,0*one])
    qs = q*0
    sn,co = np.sin(s*pi/2),np.cos(s*pi/2)
    for sign,j,k in path(parts):
        phi = j*y+k*z
        u,v = -sign*np.sin(phi),sign*np.cos(phi)
        step = np.array([one*co,u*sn,v*sn,0*one])
        slope = (pi/2)*np.array([-one*sn,u*co,v*co,0*one])
        qs = qmul(step,qs)+qmul(slope,q)
        q = qmul(step,q)
    def derivative(axis):
        a = np.fft.fftfreq(n,1/n)*2j*pi
        amp = a[:,None] if axis==1 else a[None,:]
        return np.fft.ifft(np.fft.fft(q,axis=axis)*amp,axis=axis).real
    return q, qs, derivative(1), derivative(2)


def read(parts):
    t, w = np.polynomial.legendre.leggauss(24)
    total = 0.
    for s,weight in zip((t+1)/2,w/2):
        matrix = np.array(spectrum(parts,s)).transpose(2,3,1,0)
        total -= weight*np.mean(np.linalg.det(matrix))/(2*pi**2)
    q,_,qy,qz = spectrum(parts,1.)
    def turn(dq):
        return -np.mean(q[0]*dq[3]-q[3]*dq[0])/(2*pi)
    return [float(turn(qy)),float(turn(qz)),float(total)]


def price():
    # r/R in (0,1). Flat transition on (1/4,3/4).
    t,wt = np.polynomial.legendre.leggauss(144)
    r = .5+.25*t
    theta = pi/2*(1-np.tanh(t/(1-t*t)))
    decay = np.exp(-2*np.abs(t/(1-t*t)))
    speed = 2*pi*(1+t*t)/(1-t*t)**2*4*decay/(1+decay)**2
    circle = np.sin(theta)/r
    out = [2*pi*.25*(wt @ (r*circle*speed))]
    for R in [1.,.25,.0625]:
        w = np.sqrt((R**2+speed**2)*(R**2+circle**2))-R**2
        out.append(2*pi*.25*(wt @ (r*w)))
    return list(map(float,out))


def compute_data():
    x,y,a,b = (1,0,0),(0,1,0),(-1,0,0),(0,-1,0)
    cases = dict(first=[x,y,a,b], second=[a,y,x,b], paired=[x,a,y,b],
                 twist=[(1,0,1),a], opposite=[(1,0,-1),a], unclosed=[x,y])
    out = {}
    for key,parts in cases.items():
        cuts = len(parts)//2
        both = product(areas(parts[:cuts]),areas(parts[cuts:]))
        line = (0,0,0)
        for part in parts:
            line = product(line,areas([part]))
        if areas(parts)!=both or both!=line:
            raise ValueError(key)
        out[key] = list(both)+read(parts)
    left = areas([x,y])
    right = areas([x,a,a,b])
    moved = product(product(inverse(x),left),x)
    newright = product(product(inverse(x),right),x)
    out['walls'] = list(left+moved+areas([y,x])+product(left,right)+product(moved,newright))
    out['price'] = price()
    return out

replay_data = compute_data
