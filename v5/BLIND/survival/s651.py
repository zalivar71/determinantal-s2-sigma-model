from pathlib import Path
from copy import deepcopy
import json
import numpy as np
from scipy.special import roots_legendre, i0, i1

a,omega = .6,.42
b = np.sqrt(1-a*a)
mu,k,c = np.sqrt(a*a-omega**2)/b,2*omega/b,a*omega/b**2
radii = (1,2,4)
meshes = (64,128,256)
cuts = (16,24,32)
eps = (.04,.02,.01)
pi = np.pi


def require(test,label):
    if not test:
        raise ValueError(label)


def exterior(R,L,y,wt):
    x = L*(1+y)/2
    r = R+x
    F = np.exp(-mu*r)/r
    p = 2*mu+24*(y+1)/R
    A = c*24*wt/R*np.exp(-p*R)/(p*p+k*k)
    B,dB = A.sum(),-np.sum(p*A)
    source = wt*L/2*c*r*F**2
    alt = np.sum(source*np.sin(k*x))/k
    slope = -np.sum(source*np.cos(k*x))
    test = np.sum(np.exp(-1j*k*r)*source)
    C = np.exp(-1j*k*R)*(dB+1j*k*B)
    add = np.exp(-1j*k*R)*(-k*np.sin(k*R)+1j*k*np.cos(k*R))
    obs = 2*pi*b*L/2*np.sum(wt*r*r*F**2*(mu**2+(mu+1/r)**2))
    goal = 2*pi*b*(mu+1/R)*np.exp(-2*mu*R)
    return dict(R=R,L=L,n=len(y),B=B,dB=dB,alt=alt,slope=slope,obs=obs,goal=goal,
                leak=abs(C+test),removed=abs(test),extra=abs(add+C+test-(C+test)))


def weight(R,y,wt):
    t = 2*y
    g = (1-y*y)**6
    dg = -6*y*(1-y*y)**5
    geom = np.sqrt(1-y*y)*a/b
    z = geom*R
    phase = np.cos(omega*(t[None,:]-R*y[:,None]/b))
    base = wt[:,None]*wt[None,:]*phase
    psi = np.sum(base*i0(z)[:,None]*g[None,:])
    dr = np.sum(base*((geom*i1(z))[:,None]*g[None,:]+
                      (y/b*i0(z))[:,None]*dg[None,:]))
    F = np.exp(-mu*R)/R
    G = np.sinh(mu*R)/(mu*R)
    B = -4*pi*b*R**2*F*((mu+1/R)*psi+dr)
    control = 4*pi*b*R**2*(psi*(np.cosh(mu*R)-G)/R-G*dr)
    center = -8*pi*b*np.sum(wt*g*np.cos(omega*t))
    return dict(R=R,n=len(y),psi=psi,dr=dr,measured=B,center=center,regular=control)


def sample(row,e,sign):
    R,B,dB = row['R'],row['B'],row['dB']
    t = sign*pi/(4*omega)
    ddB = c*np.exp(-2*mu*R)/R-k**2*B

    def currents(time,r,scale):
        F = np.exp(-mu*r)/r
        f = e*F*np.cos(omega*time)
        ft,fr = -e*omega*F*np.sin(omega*time),-(mu+1/r)*f
        x = r-R
        Z = scale*e*e*(B+x*(dB+x*ddB/2))
        dZ = scale*e*e*(dB+x*ddB)
        ut = 2*omega*Z*np.cos(2*omega*time)/r
        ur = (dZ-Z/r)*np.sin(2*omega*time)/r
        cs = np.cos(f)
        vt = a+ut
        d = np.sqrt(1+fr**2-ft**2+cs**2*(ur**2-vt**2-(ft*ur-fr*vt)**2))
        q = cs**2*((1+fr**2)*vt-ft*fr*ur)/d
        j = -cs**2*((1-ft**2)*ur+ft*fr*vt)/d
        S = -(ft*fr+cs**2*ur*vt)/d
        return q,j,S,ft,fr,cs,ut,ur

    def divergence(scale):
        h = 1.e-20j
        return (currents(t+h,R,scale)[0].imag+
                ((R+h)**2*currents(t,R+h,scale)[1]).imag/R**2)/h.imag/e**2

    q,j,S,ft,fr,cs,ut,ur = currents(t,R,1.)
    V = np.array([ft,cs*(a+ut)])
    G = np.array([fr,cs*ur])
    M = np.eye(2)+np.outer(G,G)-np.outer(V,V)
    direct = -np.sqrt(np.linalg.det(M))*G @ np.linalg.solve(M,[ft,cs*ut])
    F = np.exp(-mu*R)/R
    pred = -sign*b*omega/2*(mu+1/R)*F**2
    return dict(R=R,e=e,sign=sign,J=(S-a*j)/e**2,pred=pred,
                cross=abs(direct-(S-a*j)),div=divergence(1.),omit=divergence(0.),
                wrong=a*omega*F**2/b**3)


def strong():
    rng = np.random.default_rng(651)
    H = (1+b)/(1-a)
    constant = 100*(1+H)**4/(a*b*b)
    rows = []
    for scale in np.geomspace(1.e-4,10.,200):
        f = scale*rng.normal()
        G = scale*rng.normal(size=(2,3))
        K = np.array([0.,np.cos(f)])
        vertical = np.array([np.cos(f),0.])
        P = a/b*K+scale*rng.normal(size=2)
        C = np.eye(2)+G @ G.T
        det = np.linalg.det(C)
        h = np.sqrt(det+P @ C @ P)
        V = C @ P/h
        M = C-np.outer(V,V)
        d = np.sqrt(np.linalg.det(M))
        lam = d*np.linalg.inv(M)
        rec = lam @ V
        w = h-a*K @ P-b
        Q = np.trace(G.T @ lam @ G)-V @ rec
        rem = (abs(vertical@(rec-V/b))+np.linalg.norm(vertical@(lam-b*np.eye(2))@G)+
               abs((Q+a*a/b)*np.sin(f)))
        err = max(abs(d*h/det-1),np.linalg.norm(h*V-C @ rec)/(1+np.linalg.norm(h*V)))
        rows.append(dict(scale=scale,w=w,rem=rem,err=err,bound=constant*w))
    return rows


def compute():
    ext,ball,points = [],[],[]
    for n in meshes:
        y,wt = roots_legendre(n)
        for R in radii:
            ball.append(weight(R,y,wt))
            for L in cuts:
                ext.append(exterior(R,L,y,wt))
            if n==meshes[-1]:
                points.extend(sample(ext[-1],e,s) for s in (-1,1) for e in eps)
    return dict(ext=ext,ball=ball,points=points,strong=strong())


def audit(d):
    require(tuple(map(len,(d['ext'],d['ball'],d['points'],d['strong'])))==(27,9,18,200),'sample')
    stats = []
    for R in radii:
        x = [v for v in d['ext'] if v['R']==R]
        y = [v for v in d['ball'] if v['R']==R]
        v,u = x[-1],y[-1]
        require(abs(v['obs']-v['goal'])<1e-8,'balance')
        require(v['B']>0 and v['dB']<-2*mu*v['B'] and v['removed']>1.e-5 and
                abs(v['extra']-k)<1e-10,'harmonic')
        err = max(abs(v['B']-v['alt']),abs(v['dB']-v['slope']),v['leak'])
        keys = ['B','dB','alt','slope','obs','leak','removed']
        mesh,cut = [max(abs(v[j]-z[j]) for j in keys) for z in (x[-4],x[-2])]
        require(max(err,mesh,cut)<1.e-8,'tail')
        signal = max(abs(u['measured']-u['center']),abs(u['regular']),
                     max(abs(u[j]-y[-2][j]) for j in ('measured','regular','center')))
        require(signal<1e-9 and abs(u['measured'])>1,'center')
        stats.append(dict(R=R,err=err,mesh=mesh,cut=cut,signal=signal))
    for i,z in enumerate(d['points']):
        require(z['J']*z['sign']<0 and z['cross']<1e-12,'direction')
        require(abs(z['omit'])>.5*z['wrong'],'omission')
        if z['e']==eps[-1]:
            prev = d['points'][i-1]
            for key,ref in [('J',z['pred']),('div',0.)]:
                require(abs(z[key]-ref)<.003 and abs(z[key]-ref)<=.5*abs(prev[key]-ref)+1e-10,'order')
    require(all(v['err']<1.e-8 and 0<v['w'] and v['rem']<=v['bound'] for v in d['strong']),'jet')
    return dict(rows=stats,jet=max(v['err'] for v in d['strong']),
                ratio=max(v['rem']/v['w'] for v in d['strong']))


def mutations(d):
    for group,key,value in [('ext','obs',0.),('ext','B',0.),('ball','regular',1.),
                            ('points','J',0.),('strong','bound',0.)]:
        q = deepcopy(d)
        q[group][-1][key] = value
        yield q
