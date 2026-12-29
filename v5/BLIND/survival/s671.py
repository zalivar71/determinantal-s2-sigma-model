from pathlib import Path
from copy import deepcopy
from math import pi, sqrt, sin
import json
import runpy
import numpy as np
from scipy.integrate import simpson

home = Path(__file__).resolve().parents[1]
parent = Path(__file__).parent
n,j = 5,7
L = sqrt(n**3*sin(pi/n)/pi)
steps = [1.e-4,5.e-5]


def require(test, name):
    if not test:
        raise ValueError(name)


def prices(row,branch):
    m,k,N = row['m'],row['k'],row['N']
    mult = 2*pi
    vals = np.zeros(3)
    for i,edge in enumerate(row['edges']):
        x,u,p0 = branch(m,k,edge,i==0,N)
        if i:
            x,u,p0 = x[::-1],u[::-1],p0[::-1]
        y = L*np.exp(x)
        s2 = 1-np.tanh(n*x)**2
        q = 1/(1+k*k*n*n*s2/y**2)
        D = p0/q + m*k*k*n*s2*u
        B = y*y*u*u
        vals += [simpson(a,x=x) for a in (B,q*D*D,q*k*k*s2*m*m*B)]
    grad,mass = mult*vals[1:]/vals[0]
    H = (grad+mass+mult*m*m)/2
    d = (grad+mass-mult*m*m)/2
    return dict(m=m,k=k,N=N,e=H+d,d=d,H=H,s=-row['scale'],
                l=-mult*k**2*row['slope'],Omega=-row['scale']*k/(8*pi*n))


def tensor(h):
    rows = []
    # Independent first jets. At the point itself the tangent variation is zero.
    for a in (.3,1.,2.):
        for k in (.4,1.3):
            p = np.array([0.,k])
            X = np.array([[.2,-.7],[.9,.4]])
            dot = np.array([-.8,.6])
            def original(t):
                G = np.column_stack((-a*np.eye(2)+t*X,p))
                v = -p+t*dot
                M = np.eye(2)+G @ G.T-np.outer(v,v)
                det = np.sqrt(np.linalg.det(M))
                lam = det*np.linalg.inv(M)
                w = v @ lam @ v-1+det
                tension = p @ lam @ p+1-det
                return w-tension-2*np.linalg.det(G[:,:2])
            fd = (original(h)+original(-h)-2*original(0.))/(2*h*h)
            D = (X[0,0]-X[1,1])**2+(X[1,0]+X[0,1])**2
            exact = (D+k*k*(dot @ dot))/(1+a*a)
            rows.append(abs(fd-exact)/(1+abs(exact)))
    return float(max(rows))


def dipole(h,sg):
    r = np.linspace(.7*L,1.4*L,513)[:,None]
    az = np.arange(64)*2*pi/64
    z = r*np.exp(1j*az)
    c = np.tanh(n*np.log(r/L))
    p = 1-c*c
    g = n*n*p/r**2
    q = 1/(1+g)
    arg = pi*(r-.7*L)/(.7*L)
    f = np.sin(arg)**4
    df = 4*np.sin(arg)**3*np.cos(arg)*pi/(.7*L)
    U = D = 0.
    for label,coeff in [(6,1.),(7,.5*sg)]:
        wave = coeff*np.exp(1j*label*az)
        U = U+f*wave
        D = D+(df+(n*c-label)*f/r)*wave
    dc = n*p/r
    def integ(v):
        return float(2*pi*simpson(np.mean(v*r,axis=1),x=r[:,0]))
    b = q*(1-q)*abs(D-dc*U)**2 + (2*c-1-p)*abs(U)**2
    prediction = -2*integ(z.real*b)
    def minus_L2(t):
        # f(z)=z+t*z^2, |f'(f^{-1}(z))|^2=|1+4tz|
        J = abs(1+4*t*z)
        Q = 1/(1+J*g)
        B = -1j*c*U+1j*Q*J*dc*D
        return integ((Q*J*abs(D)**2-(1+Q*p)*abs(U)**2
                      -2*((1j*U).conjugate()*B).real)/(2*J))
    fd = (minus_L2(h)-minus_L2(-h))/(2*h)
    return dict(h=h,sg=sg,pred=prediction,fd=fd,err=abs(fd-prediction)/(1+abs(prediction)))


def tail(B):
    # v0=r, vp=2*r+r^(-p) in r dr. Compute Schur complement analytically.
    den = (B**4-1)/4
    return dict(B=B,good=(1-B**-2)/2-(B-1)**2/den,
                bad=np.log(B)-((B*B-1)/2)**2/den)


def compute():
    branch = runpy.run_path(str(parent/'s670.py'))['branch']
    rows = json.loads((parent/'670-data.json').read_text())['rows']
    return dict(prices=[prices(r,branch) for r in rows if r['edges'][1]==55.],
                tensor=[tensor(h) for h in steps],
                shape=[dipole(h,s) for h in steps for s in (1,-1,0)],
                tails=[tail(b) for b in (10.,100.,1000.)])


def audit(data):
    pp = data['prices']
    require(len(pp)==4 and all(r['l']>0 and r['s']>0 for r in pp),'slope')
    ident = max(abs(r['e']-r['s']-r['l'])/r['e'] for r in pp)
    delta = max(abs(a['e']/b['e']-1) for a,b in zip(pp[::2],pp[1::2]))
    require(ident<1.e-6 and delta<1.e-4 and all(r['e']>r['s'] for r in pp),'price')
    require(max(data['tensor'])<1.e-4,'tensor')
    ss = data['shape']
    require(max(r['err'] for r in ss)<1.e-4 and all(
        abs(a['pred'])>1.e-4 and abs(a['pred']+b['pred'])<1.e-8
        and abs(c['pred'])<1.e-8 for a,b,c in zip(ss[::3],ss[1::3],ss[2::3])),'dipole')
    t = data['tails']
    require(all(0<r['good']<.5 for r in t) and t[-1]['bad']>t[0]['bad']+4,'tail')
    return dict(ident=ident,delta=delta,tensor=max(data['tensor']),dipole=max(r['err'] for r in ss))


def mutations(data):
    for i in range(5):
        d = deepcopy(data)
        if i==0:
            d['prices'][0]['l'] *= -1
        elif i==1:
            d['prices'][1]['e'] = d['prices'][1]['s']
        elif i==2:
            d['tensor'][0] = 1.
        elif i==3:
            d['shape'][0]['pred'] *= -1
        else:
            d['tails'][-1]['bad'] = 0.
        yield d
