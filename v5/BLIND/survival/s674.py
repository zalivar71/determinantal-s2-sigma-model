from pathlib import Path
from copy import deepcopy
from math import pi, sqrt, sin, acos
import json
import numpy as np
from scipy.integrate import simpson

folder = Path(__file__).resolve().parents[1]
n,k,lam,Nc = 5,.1,-4.,12
beta,height = 1/sqrt(2),.05
grids = [1024,2048]
dh = 1.e-5


def require(ok,name):
    if not ok:
        raise ValueError(name)


def err(x,y):
    return abs(x-y)/(1+abs(y))


def xyz(u,b,h):
    w = np.exp(1j*u)
    def vec(p,z):
        return np.column_stack((p.real,p.imag,z))
    return (vec(w+b/w**2,h*np.sin(3*u)),
            vec(1j*(w-2*b/w**2),3*h*np.cos(3*u)),
            vec(-w-4*b/w**2,-9*h*np.sin(3*u)))


def dot(a,b):
    return np.sum(a*b,axis=-1)


def geom(N):
    u = np.arange(N)*2*pi/N
    cos = np.cos(3*u)
    def norm(a):
        return np.sqrt(dot(a,a))
    X,X1,X2 = xyz(u,beta,height)
    speed = norm(X1)
    scale = 1/speed.mean()
    w = scale*speed
    gamma = X*scale
    t = X1/speed[:,None]
    dt = (X2-dot(X2,t)[:,None]*t)/speed[:,None]
    Z = np.array([0.,0.,1.])
    def normal(a):
        return a-dot(t,a)[:,None]*t
    def min_gram(vecs):
        Y = np.stack([normal(v) for v in vecs])
        return np.linalg.eigvalsh(np.einsum('ijk,ljk,j->il',Y,Y,w)/N)[0]
    gram = min_gram([gamma,Z])
    gram6 = min_gram([*np.eye(3),*[np.cross(e,gamma) for e in np.eye(3)]])
    N1 = normal(Z)
    N1 /= norm(N1)[:,None]
    N2 = np.cross(N1,t)
    freqs = np.fft.fftfreq(N,1/N)
    dN1 = np.fft.ifft(1j*freqs[:,None]*np.fft.fft(N1,axis=0),axis=0).real
    omega = dot(dN1,N2).mean()
    d2 = 1+(2*beta)**2-4*beta*cos
    psi = 1-3*((2*beta)**2-2*beta*cos)/d2
    def spin(h):
        return np.mean(-3*h*cos*psi/np.sqrt(d2+9*h*h*cos*cos))
    deriv = np.mean(-3*cos*psi*d2/(d2+9*height**2*cos*cos)**1.5)
    fd = (spin(height+dh)-spin(height-dh))/(2*dh)
    # Parallel transport by the shortest rotation between consecutive tangents.
    axis = np.cross(t,np.roll(t,-1,axis=0))
    denom = 1+dot(t,np.roll(t,-1,axis=0))
    v = N1[0].copy()
    for a,d in zip(axis,denom):
        av = np.cross(a,v)
        v += av+np.cross(a,av)/d
    turn = np.arctan2(v @ N2[0],v @ N1[0])/(2*pi)
    areas = []
    for b in (beta-.01,beta,beta+.01):
        x,y,_ = xyz(u,b,height)
        areas.append(float(np.mean(np.cross(x,y)[:,2])/norm(y).mean()**2))
    K2 = np.mean(dot(dt,dt)/w)
    return dict(N=N,area=areas[1],areas=areas,scale=scale,spin=omega,formula=spin(height),
                turn=turn,deriv=deriv,fd=fd,gram=gram,gram6=gram6,K2=K2)


def links(omega):
    d = acos(1/(2*beta))
    u = np.arange(3)*2*pi/3
    x,t,_ = xyz(u+d,beta,height)
    y,r,_ = xyz(u-d,beta,height)
    sgn = np.sign((x[:,2]-y[:,2])*np.cross(t,r)[:,2])
    lf = int(sum(sgn))
    gauges = []
    for l in [0,2]:
        M = Nc-n*l
        link = lf-l
        gauges.append(dict(l=l,M=M,link=link,H=n*n*link-n*M,
                           T=M+n*(omega+l),W=link+omega+l))
    return dict(signs=sgn.tolist(),gap=float(np.max(abs(x[:,:2]-y[:,:2]))),gauges=gauges)


def moment(row):
    N,omega = row['N'],row['spin']
    x = np.arange(N)*2*pi/N
    h = 1+.5*np.cos(x)
    a = -.25*n*k*np.sin(x)/h
    b = k*(1+lam*np.cos(x))
    u = a*a+b*b
    C = 4*pi*pi/(n*n*sin(pi/n))
    ell2 = 4*pi*n*h/(C*np.mean(u*h))
    def phase(f):
        pred = 2*n*omega*C*np.mean(f*ell2*b)
        def value(t):
            return n*omega*C*np.mean(ell2*b*np.exp(2*t*f))
        fd = (value(dh)-value(-dh))/(2*dh)
        return pred,fd
    flat,flatfd = phase(1.)
    signal,fd = phase(b)
    y = np.linspace(-4.,4.,N+1)
    radial = 2*pi*simpson(np.exp(4*y)/np.cosh(n*y)**2,x=y)
    D2 = radial*np.mean(ell2**2*u)
    G2 = 2*pi*n*n*simpson(np.exp(2*y)/np.cosh(n*y)**2,x=y)*np.mean(ell2)
    unit = np.exp(1j*np.arange(128)*2*pi/128)
    K = (.6+.8j)*np.sqrt(row['K2'])
    def test(bend,probe):
        XX = probe.conjugate()*unit**2
        q = (bend.conjugate()*XX).real.mean()
        v = 4*np.mean((bend.conjugate()*unit).real*(probe.conjugate()*unit).real)
        return q*(D2-G2)+v*D2
    theory = 16*pi*pi*np.mean(ell2**2*u)*row['K2']/(n*n*sin(2*pi/n))
    return dict(N=N,flat=flat,flatfd=flatfd,phase=signal,fd=fd,shape=test(K,K),
                fixed=test(-K,K),moving=test(-K,-K),theory=theory)


def compute():
    rows = [geom(N) for N in grids]
    return dict(curves=rows,link=links(rows[-1]['spin']),tests=[moment(r) for r in rows])


def audit(data):
    l = data['link']
    a,b = l['gauges']
    require(l['signs']==[-1.]*3 and l['gap']<1.e-8 and a['H']==b['H']==-135 and
            max(abs(a[t]-b[t]) for t in ['W','T'])<1.e-8,'link')
    g = data['curves']
    require(all(abs(r['turn']+r['spin'])<1.e-4 and err(r['spin'],r['formula'])<1.e-6
                and 0<r['spin']<.5 and err(r['fd'],r['deriv'])<1.e-6 for r in g),'turn')
    require(all(min(r['gram'],r['gram6'],r['deriv'])>.000001 and r['K2']>1
                and abs(r['area'])<1.e-8 and r['areas'][0]>0>r['areas'][2] for r in g),'rank')
    tests = data['tests']
    require(all(abs(r['flat'])<1.e-8 and abs(r['flatfd'])<1.e-8 and
                r['phase']>0 and err(r['fd'],r['phase'])<1.e-6 for r in tests),'phase')
    drift = max(err(g[0][i],g[1][i]) for i in ('spin','K2','gram','gram6','deriv'))
    require(drift<1.e-6 and all(r['shape']>0 and max(err(r['shape'],r['theory']),
                err(r['fixed'],-r['shape']),err(r['moving'],r['shape']))<1.e-6 for r in tests),'shape')
    return dict(drift=drift,parallel=abs(g[-1]['turn']+g[-1]['spin']),
                phase=err(tests[-1]['fd'],tests[-1]['phase']),
                shape=err(tests[-1]['shape'],tests[-1]['theory']))


def mutations(data):
    for i in range(5):
        d = deepcopy(data)
        if i==0:
            d['link']['gauges'][1]['H'] += 1
        elif i==1:
            d['curves'][0]['turn'] *= -1
        elif i==2:
            d['curves'][0]['gram6'] = 0.
        elif i==3:
            d['tests'][0]['phase'] = 0.
        else:
            d['tests'][0]['shape'] = 0.
        yield d
