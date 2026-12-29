from pathlib import Path
from copy import deepcopy
import json
import numpy as np
from scipy.special import roots_legendre

mesh = (48,96,192)
rotors = (0.,.6)
phases = (0.,.7,-.7)
pi = np.pi


def require(ok,key):
    if not ok:
        raise ValueError(key)


def err(x):
    return float(np.max(np.abs(x)))


def layer(n,a,delta):
    y,w = roots_legendre(n)
    v = y[None,:]
    s = (1+y[:,None])/2
    r = (1+15*s)**.25
    wt = 2*pi*15/(4*r)*w[:,None]/2*w[None,:]
    b = np.sqrt(1-a*a)

    def state(s,v):
        A = .55*np.exp(1-1/(4*s*(1-s)))
        H = np.sqrt(1+A*A)
        gamma = a*A/(H+1)
        theta = pi*v+delta*(2*s-1)
        den = 1+gamma**2-2*gamma*np.cos(theta)
        real = ((1+gamma**2)*np.cos(theta)-2*gamma)/den
        imag = (1-gamma**2)*np.sin(theta)/den
        q,p = (a*H+A*real)/b,A*imag
        h = np.sqrt(1+q*q+p*p)
        return q,p,h,A,H,real

    q,p,h,A,H,real = state(s,v)
    price = b*(H-1)
    wr = b*A*A/H*(1-2*s)/(4*s**2*(1-s)**2)*4*r**3/15
    Jt = -wr/h**2
    hstep = 1e-20
    Q,P,hc = state(s+1j*hstep*4*r**3*v/15,v+1j*hstep*(1-v*v)/r)[:3]
    Dq = np.imag(Q/hc)/hstep
    Dp = np.imag(P/hc)/hstep
    x,z = q/h-a,p/h
    projected = -(Dq*((1+q*q)*x+q*p*z)+Dp*((1+p*p)*z+q*p*x))/h

    def integ(u):
        return np.sum(wt*u)

    W = integ(price)
    E = integ(h-1/b)
    inv = max(err(q-q[:,::-1]),err(p+p[:,::-1]))
    return dict(n=n,a=a,delta=delta,W=W,E=E,Q2=integ(-p),Q3=integ(q-a/b),
                D0=integ(r*v*(h-1/b)),acc=integ(v*Jt)/W,direct=integ(projected)/W,
                trace=integ(2*r*Jt),split=integ(r*Jt*(3*v*v-1)),inv=inv,
                algebra=max(err(h-(H+a*A*real)/b),err(h-a*q-b-price)))


def groups():
    half = [np.diag(d) for d in ((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))]
    all12 = [np.roll(h,j,axis=0) for h in half for j in range(3)]
    def test(G):
        A = np.mean(G,axis=0)
        B = np.mean([np.kron(g,g) for g in G],axis=0)
        I = np.eye(3).reshape(-1)
        return dict(size=len(G),first=err(A),rank=int(np.linalg.matrix_rank(B)),
                    iso=err(B-np.outer(I,I)/3))
    return [test(half),test(all12)]


def links(n,rng):
    # Proper cyclic change of target axes: e2->e1, e1->e3.
    x = rng.uniform(-.85,.85,(80,3))
    def base(x):
        z = (x[:,0]+1j*x[:,1])**n
        return np.stack((z.real,z.imag,x[:,2]),axis=1)

    def sample(x):
        Y = base(x)
        r = np.linalg.norm(Y,axis=1)
        v = np.clip((r-.01)/1.4,.001,.999)
        left,right = np.exp(-1/v),np.exp(-1/(1-v))
        f = pi*right/(left+right)
        w = np.cos(f)[:,None]
        v = Y*np.sin(f)[:,None]/r[:,None]
        u = np.array([0.,1.,0.])
        N = u+2*np.cross(v,w*u+np.cross(v,u))
        return N[:,[1,2,0]]

    alpha = 2*pi/n
    c,s = np.cos(alpha),np.sin(alpha)
    rot = np.array([[c,-s,0.],[s,c,0.],[0.,0.,1.]])
    D = np.diag([1.,-1.,-1.])
    N = sample(x)
    test = max(err(sample(x @ rot.T)-N),err(sample(x @ D)-N*[1,1,-1]),err(np.sum(N*N,axis=1)-1))
    far = 0.
    if n==1:
        D2 = np.diag([-1.,1.,-1.])
        target = np.diag([1.,-1.,-1.])
        test = max(test,err(sample(x @ D2)-N @ target))
        far = abs(target[1,1]-1)
    Z = .4+.1j
    roots = abs(Z)**(1/n)*np.exp(1j*(np.angle(Z)+2*pi*np.arange(n))/n)
    xyz = np.stack((roots.real,roots.imag,np.full(n,.2)),axis=1)
    return dict(n=n,count=len(np.unique(roots)),jac=np.min(n*n*abs(roots)**(2*n-2)),
                error=max(test,err(base(xyz)-[.4,.1,.2])),far=far)


def tilt(a,rng):
    b = np.sqrt(1-a*a)
    residual = []
    for _ in range(160):
        g = rng.uniform(-.25,.25,3)
        v = rng.uniform(-.25,.25)
        R = np.sqrt(1+g @ g-v*v)
        S = -v*g/R
        T = np.outer(g,g)/R-(R-1)*np.eye(3)
        e = (1+g @ g)/R-1
        D = 1+a*v
        V = (a+v)/D
        G = b*g/D
        gs = -a*g/D
        d = np.sqrt(1+G @ G-V*V)
        w = (1+G @ G-a*V)/d-b
        J = -(V-a)*G/d
        residual.append(max(abs(d-b*R/D),abs(w-b*(e-S @ gs)),err(J-b*b*S/D),
                            err(S-T @ gs+V*G/d-a*(g+v*gs))))
    return dict(a=a,err=max(residual),count=len(residual))


def kick(n):
    v,w = roots_legendre(n)
    s,w = (1+v)/2,w/2
    L,R = np.exp(-1/s),np.exp(-1/(1-s))
    H = L/(L+R)
    d = 1/s**2+1/(1-s)**2
    Hp = H*(1-H)*d
    Hpp = H*(1-H)*((1-2*H)*d*d-2/s**3+2/(1-s)**3)
    U = np.exp(1-1/(4*s*(1-s)))
    c = (1-2*s)/(4*s**2*(1-s)**2)
    Upp = U*(c*c-1/(2*s**2*(1-s)**2)-(1-2*s)**2/(2*s**3*(1-s)**3))
    def I(x):
        return np.sum(w*x)
    factor = I(U**4)**2
    def integral(d1,d2):
        data = []
        for length,sign in ((d1,1),(d2,-1)):
            Fp = Hp*sign/length
            Fpp = Hpp/length**2
            data.append(length*(I(H**2*Fpp*Fp)*factor+2*I(H**3*Fp)*I(U**3*Upp)*I(U**4)))
        return sum(data)
    return dict(n=n,value=integral(1,2),reverse=integral(2,1),cube=-.75*I(H*Hp**3)*factor)


def compute():
    rng = np.random.default_rng(653)
    return dict(layer=[layer(n,a,d) for n in mesh for a in rotors for d in phases],
                groups=groups(),links=[links(n,rng) for n in (1,2,3,5)],
                tilt=[tilt(a,rng) for a in rotors],kick=[kick(n) for n in mesh])


def audit(data):
    require([len(data[k]) for k in ('layer','groups','links','tilt','kick')]==[18,2,4,2,3],'samples')
    rows = []
    for i,z in enumerate(data['layer'][-6:]):
        a,delta = z['a'],z['delta']
        ref = data['layer'][-6+(i//3)*3]
        other = data['layer'][-6+(i//3)*3+(3-i%3)%3]
        sums = max(abs(z['E']-z['W']),abs(z['Q2']),abs(z['Q3']),abs(z['D0']),
                   abs(z['W']-ref['W']),abs(z['trace']-ref['trace']))
        require(sums<1e-8,'sums')
        require(z['algebra']<1e-11 and abs(z['direct']-z['acc'])<1e-9,'formula')
        require(z['trace']>0 and (z['inv']>.01 if delta else z['inv']<1e-10),'symmetry')
        if a and delta:
            require(z['acc']*delta>0 and abs(z['acc'])>1e-4 and abs(z['acc']+other['acc'])<1e-8,'sign')
        else:
            require(abs(z['acc'])<1e-8,'zero')
        if a and not delta:
            require(z['split']>1.e-4,'shape')
        def change(l,r):
            return max(abs(l[k]-r[k]) for k in ('W','E','Q2','Q3','D0','acc','trace','split'))
        fine = change(z,data['layer'][i+6])
        require(fine<2.e-6,'grid')
        rows.append(dict(a=a,delta=delta,sums=sums,fine=fine,coarse=change(data['layer'][i],data['layer'][i+6])))
    g,h = data['groups']
    require(g['first']==h['first']==0 and g['rank']==3 and h['rank']==1 and h['iso']<2e-12,'group')
    for item in data['links']:
        require(item['jac']>0 and item['count']==item['n'] and item['error']<2.e-12
                and (item['n']>1 or item['far']>1),'branch')
    require(all(t['count']>=100 and t['err']<2.e-12 for t in data['tilt']),'tilt')
    m = data['kick'][-1]
    require(abs(m['value'])>1e-4 and abs(m['value']+m['reverse'])<1e-9 and
            abs(m['value']-m['cube'])<1e-9 and abs(m['value']-data['kick'][-2]['value'])<2e-6,'kick')
    return dict(rows=rows)


def mutations(data):
    for group,i,key,value in [('layer',-1,'Q2',1.),('layer',-2,'delta',-.7),
                              ('groups',1,'rank',3),('links',1,'count',1),('tilt',1,'err',1.)]:
        q = deepcopy(data)
        q[group][i][key] = value
        yield q
