from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
import json

pdir = Path(__file__).resolve().parents[1]
n, k = 3, 1.
pi = np.pi
ell = np.sqrt(n**3*np.sin(pi/n)/pi)/k


def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2,default=float)+'\n'


def coeff(r):
    a = (r/ell)**n
    S = 2*a/(1+a*a)
    c = (a*a-1)/(1+a*a)
    h = n*S/r
    g = h*h
    p = (k*S)**2
    q = 1/(1+g)
    return c,S,h,g,p,q,1+p*q


def source(r,j):
    c,S,h,g,p,q,W = coeff(r)
    F = r*q*p*h/2
    dF = F*(2*(1-q)*(1+n*c)-3*n*c)/r
    return -(j==-1)*h+k*k*c*S*r+dF-(n*c-j-1)*F/r


def integrals(N):
    v,w = leggauss(N)
    t = (v+1)/2
    r = ell*t/(1-t)
    c,S,h,g,p,q,W = coeff(r)
    mu = pi*r*ell*w/(1-t)**2
    E = mu@(g+p)
    calc = k/(2*n*E)*((mu*r*r)@(2*p-g-q*p*g))
    byforce = k/(2*n*E)*((mu*r*r*h)@source(r,-1))
    omit = k/(2*n*E)*((mu*r*r*h)@(-h+k*k*c*S*r))
    center = -k/(2*n*E)*((mu*r*r)@(g+q*p*g))
    shape = -k/(n*E)*((mu*r*r)@p)
    # Independent angular integration using the original tangent matrices.
    tmax = 100/101
    t = t*tmax
    r = ell*t/(1-t)
    c,S,h,g,p,q,W = coeff(r)
    mu = pi*r*ell*w*tmax/(1-t)**2
    ang = 2*pi*np.arange(32)/32
    ca,sa = np.cos(ang),np.sin(ang)
    X = h[:,None,None]*np.stack([-ca,sa],-1)
    Y = h[:,None,None]*np.stack([-sa,-ca],-1)
    V = np.zeros_like(X)
    V[:,:,1] = -k*S[:,None]
    def direct(curvature):
        J = 1+curvature*r[:,None]*ca
        G = np.stack([X,Y,-V/J[...,None]],axis=-1)
        M = np.eye(2)+G @ G.swapaxes(-1,-2)-V[...,None]*V[...,None,:]
        mom = np.sqrt(np.linalg.det(M))[...,None]*np.linalg.solve(M,V[...,None])[...,0]
        return mu@(-J*np.sum(mom*Y,axis=-1)).mean(1)
    step = 1e-5
    initial = (direct(step)-direct(-step))/(2*step*E)
    return dict(N=N,E=E,V=calc,force=byforce,omit=omit,center=center,
                shape=shape,direct=initial,star=np.sqrt(2*n*calc/k))


def solve(dr,ref,first,end=80):
    dt = (.2 if first else .1)*dr
    r = (np.arange(round((end+20)/dr))+.5)*dr
    c,S,h,g,p,q,W = coeff(r)
    j = np.array([1,-1])[:,None]
    C = q*q*c+(1-q)*(j+1-q)/n
    a = n*c-j
    pot = (q*a*a-2*q*(1-q)*(1+n*c)*a-q*n*n*S*S)/(r*r)
    faces = r[:-1]+dr/2
    edges = faces*coeff(faces)[5]/dr**2
    rhs = np.stack([source(r,1),source(r,-1)])
    now = np.zeros_like(rhs,dtype=complex)
    old = .5*dt**2*rhs/W
    denom = W-1j*k*C*dt
    past = W+1j*k*C*dt
    core = (r>.7*ell)&(r<1.3*ell)
    modes = np.stack([r*S,h])
    rs = ref['star']
    pred = k*S*S*(k/2-n*ref['V']/r**2)
    miss = np.zeros_like(modes)
    jump = (modes[:,1:]-modes[:,:-1])*edges
    miss[:,1:] += jump/r[1:]
    miss[:,:-1] -= jump/r[:-1]
    if not first:
        pot = -miss/modes
    kernel = float(np.max(abs(pot*modes+miss)))
    times = {round(t/dt):t for t in (20,40,80,end)}
    out = []
    for it in range(max(times)+1):
        a0 = pot*now
        jump = (now[:,1:]-now[:,:-1])*edges
        a0[:,1:] += jump/r[1:]
        a0[:,:-1] -= jump/r[:-1]
        new = (2*W*now-past*old+dt*dt*(rhs-a0))/denom
        if it in times:
            t = times[it]
            vel = (new-old)/(2*dt)
            der = np.gradient(now,dr,axis=1)
            D = der+a*now/r
            dpi = W*vel-1j*k*c*now+1j*k*q*(r*g/n)*D
            flux = (h*dpi.real+k*S*der.imag).sum(0)/t
            slopes = np.sum((now*modes*r)[:,core],axis=1)/(t*np.sum((r*modes**2)[:,core],axis=1))
            rings = []
            for lo,hi in ((.7,.9),(1.1,1.3)):
                keep = (r>rs*lo)&(r<rs*hi)
                rings.append([np.average(u[keep],weights=r[keep]) for u in (flux,pred)])
            out.append(dict(t=t,V=slopes[1].imag,plus=slopes[0].imag,
                            real=slopes.real.tolist(),rings=rings))
        old,now = now,new
    return dict(dr=dr,dt=dt,rows=out,**({} if first else dict(kernel=kernel)))


def test_outer(L):
    z,w = leggauss(80)
    r = np.exp(.5*(1+z)*np.log(L))[:,None]
    ang = np.arange(64)*2*pi/64
    Z = r*np.exp(1j*ang)
    ep = L**(-3.)
    J = 1+ep*Z.real
    density = (1/J-J)*np.real((2/Z**2)*np.conj(2/Z))
    integral = 2*pi*.5*np.log(L)*(w@((r*r*density).mean(1)))
    x,y = .46*L,.29*L
    def K(z):
        return -.5*ep*(abs(z)**2+np.conj(z)**2*np.log(abs(z)/L))
    z0 = x+1j*y
    step = .0002*L
    lap = (sum(K(z0+d) for d in [step,-step,1j*step,-1j*step])-4*K(z0))/step**2
    want = -4*ep*x/z0
    return dict(L=L,integral=integral,ratio=integral/(-8*pi*ep*np.log(L)),
                lap=[lap.real,lap.imag],exact=[want.real,want.imag])


def compute(first=False):
    coeffs = [integrals(N) for N in [160,240]]
    return dict(n=n,k=k,ell=ell,coeffs=coeffs,radial=[solve(h,coeffs[-1],first) for h in (.08,.04)],
                outer=[test_outer(L) for L in (16,64,256)])


def extra():
    return solve(.04,integrals(240),False,160)
