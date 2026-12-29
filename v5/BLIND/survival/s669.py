from copy import deepcopy
from math import pi, exp, sqrt, sin, tanh, log, cos
from pathlib import Path
import numpy as np
import json

n = 5
N = 13
ks = [32,64,128]
steps = [32,64]
gamma = .1
a0 = .5
ell = sqrt(n**3*sin(pi/n)/pi)
angles = np.arange(N)*2*pi/N
js = np.arange(-n,n-1)
labels = [(int(j),s) for j in js for s in (1,1j) if j or s==1]
target = labels.index((1,1))


def require(ok,name):
    if not ok:
        raise ValueError(name)


def local(r,k):
    c = tanh(n*log(r/ell))
    p = k*k*(1-c*c)
    g = n*n*p/r**2
    b = -n*p/r
    return c,p,g,b


def ray(k,sg,gam,nt):
    r0 = ell*exp(sg*a0/n)
    L = r0
    def rhs(y):
        r,theta,h = y[:3].real
        c,p,g,b = local(r,k)
        X = L/r
        m = 1+g+p
        den = sqrt((b*X)**2+m*(X*X+h*h))
        w = (X*X+h*h)/(den-b*X)
        mp = (-2*n*c*(p+g)-2*g)/r
        bp = b*(-2*n*c-1)/r
        dp = (mp*w*w-2*(bp-b/r)*X*w+2*X**2/r)/(2*den)
        change = (b*((2*c-js/n)*X+1j*(js/n)*h)-w*(c*(g+p)-g*js/n))/den
        change *= (r/ell)**js*np.exp(1j*js*theta)
        return np.r_[h/den,(b*w+X)/(den*r),dp,change], w
    y = np.r_[r0,0.,gam,np.zeros(len(js),complex)]
    w0 = rhs(y)[1]
    dt = 2*pi/nt
    for _ in range(nt):
        a = rhs(y)[0]
        b = rhs(y+a*dt/2)[0]
        c = rhs(y+b*dt/2)[0]
        d = rhs(y+c*dt)[0]
        y += dt*(a+2*b+2*c+d)/6
    end = y[0].real
    spin = -(local(end,k)[0]-local(r0,k)[0])/w0
    drift = 2*pi*gam*r0/(k*k*n*(1-tanh(a0)**2))
    item = dict(sg=sg,omega=w0,freq=abs(float(rhs(y)[1]/w0-1)),dx=float(end-r0),
                drift=drift,spin=float(spin),da=float(y[1].real))
    return y[3:]/(2*pi),item


def columns(coeff):
    return np.array([(s*coeff[j+n]*np.exp(1j*j*angles)).real for j,s in labels])


def symbol(k,sg):
    r = ell*exp(sg*a0/n)
    c,p,g,b = local(r,k)
    speed = sqrt(p)
    G = np.array([[0,-sqrt(g),0,0],[-speed,0,-sqrt(g),speed]])
    metric = np.diag([-1.,1.,1.,1.])+G.T @ G
    inv = np.linalg.inv(metric)
    a = 1+g+p
    err = 0.
    h = gamma
    d = sqrt(b*b+a*(1+h*h))
    w = (1+h*h)/(d-b)
    for root in (w,(b-d)/a):
        v = np.array([-root,h,1.,0.])
        err = max(err,abs(float(v @ inv @ v))*(1+g))
    old = sqrt((1+h*h)/a)
    # Independent perturbation of the rational stereographic coordinate.
    alpha = .37
    z = r*np.exp(1j*alpha)
    def logfreq(j,s,t):
        base = (ell/z)**n
        u = t*s*(z/ell)**j
        profile = base*(1+u)
        derivative = base*(-n+(j-n)*u)/z
        power = 4*k*k/(1+abs(profile)**2)**2
        kval = power*abs(profile)**2
        grad = power*abs(derivative)**2
        dot = power*(profile.conjugate()*derivative*np.exp(1j*alpha)*(h+1j)).imag
        return log((1+h*h)/(sqrt(dot**2+(1+kval+grad)*(1+h*h))-dot))
    deriv = 0.
    for j,s in labels+[(0,1j)]:
        u = s*(z/ell)**j
        pred = (b*((2*c-j/n)*u.real-j/n*h*u.imag)-w*(c*(g+p)-g*j/n)*u.real)/d
        diff = (logfreq(j,s,1e-6)-logfreq(j,s,-1e-6))/2e-6
        deriv = max(deriv,abs(float(pred)-diff)/(1+abs(diff)))
    return dict(k=k,sg=sg,metric=err,old=abs(old/w-1),deriv=deriv)


def rank(M):
    norms = np.linalg.norm(M,axis=1)
    D = M/np.where(norms>0,norms,1.)[:,None]
    sv = np.linalg.svd(D,compute_uv=False)
    return int(np.sum(sv>1e-9)),float(min(sv))


def build(k,gam,nt):
    paths = []
    cols = []
    for sg in (-1,1):
        coeff,item = ray(k,sg,gam,nt)
        paths.append(item)
        C = columns(coeff)
        for factor in [1.,-.5]:
            cols.append(np.vstack([C,np.full(N,item['spin']*factor)]))
    M = np.hstack(cols)
    # Ratio 1:2 removes the phase for the initial equal distribution.
    base = np.tile(np.repeat([1.,2.],N),2)
    b = np.eye(18)[target]
    w = base+np.linalg.lstsq(M,b-M @ base,rcond=None)[0]
    rk,sv = rank(M)
    return dict(k=k,gam=gam,nt=nt,paths=paths,matrix=M.tolist(),weights=w.tolist(),
                rank=rk,sv=sv,low=float(min(w)),err=float(max(abs(M @ w-b))))


def compute():
    mats = [columns(-np.exp(js*s*a0/n)*(2*tanh(s*a0)-js/n)) for s in (-1,1)]
    both = np.hstack(mats)
    runs = [build(k,g,h) for k,g in [(x,gamma) for x in ks]+[(ks[-1],-gamma)] for h in steps]
    return dict(limit=dict(rank=rank(both)[0],sv=rank(both)[1],single=rank(mats[0])[0],
                           total=float(max(abs(both.sum(axis=1)))),matrix=both.tolist()),
                runs=runs,symbol=[symbol(k,s) for k in ks for s in (-1,1)])


def audit(data):
    q = data['symbol']
    require(len(q)==6 and max(t['metric'] for t in q)<1e-6 and min(t['old'] for t in q)>.1,'mixed')
    require(max(t['deriv'] for t in q)<1e-6,'derivative')
    runs = data['runs']
    require(len(runs)==8,'inventory')
    delta = max(float(np.max(abs(np.array(u['matrix'])-v['matrix']))) for u,v in zip(runs[::2],runs[1::2]))
    drift = max(abs(p['dx']/p['drift']-1) for t in runs if t['k']==ks[-1] for p in t['paths'])
    require(delta<1e-7 and drift<.02 and all(p['dx']*t['gam']>0 and p['freq']<1e-8 for t in runs for p in t['paths']),'transport')
    L = data['limit']
    require(L['rank']==17 and L['single']<17 and L['total']<1e-9,'rank')
    for t in runs:
        M = np.array(t['matrix'])
        w = np.array(t['weights'])
        require(t['rank']==18 and rank(M)[0]==18 and
                np.max(abs(M[-1].reshape(4,N)[::2]+2*M[-1].reshape(4,N)[1::2]))<1e-10,'rank')
        require(min(w)>0 and t['low']>0 and t['err']<1e-8 and max(abs(M @ w-np.eye(18)[target]))<1e-8,'weights')
    return dict(delta=delta,drift=drift,metric=max(t['metric'] for t in q),
                derivative=max(t['deriv'] for t in q),low=min(t['low'] for t in runs))


def mutations(data):
    for i in range(5):
        d = deepcopy(data)
        if i==0:
            d['symbol'][0]['metric'] = 1.
        elif i==1:
            d['symbol'][0]['deriv'] = 1.
        elif i==2:
            d['runs'][0]['paths'][0]['dx'] *= -1
        elif i==3:
            d['limit']['rank'] = 16
        else:
            d['runs'][0]['weights'][0] = -1.
        yield d
