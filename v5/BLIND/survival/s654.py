from pathlib import Path
from copy import deepcopy
import json
import numpy as np
from scipy.special import roots_legendre

mesh = (48,96,192)
rotors = (0.,.6,.85)
sizes = (8,16,32,64,128)
pi = np.pi


def require(ok,key):
    if not ok:
        raise ValueError(key)


def err(x):
    return float(np.max(np.abs(x)))


def coords(n):
    y,w = roots_legendre(n)
    r = (y[:,None]+1)/2
    v = y[None,:]
    wt = pi*r*r*w[:,None]*w[None,:]
    f = .7*np.exp(1-1/(1-r*r))
    g = -2*r/(1-r*r)**2
    gp = -2/(1-r*r)**2-8*r*r/(1-r*r)**3
    return r,v,wt,f,f*g,f*(gp+g*g)


def pair(n,a):
    r,y,wt,f,g,gp = coords(n)
    b = np.sqrt(1-a*a)
    d = np.sqrt(b*b+g*g)
    C = 1+g*g
    q = a/d
    x,z = r*y,g*y
    qt = b*b*gp/d**3+2*g/(r*d)
    qn = -a*g*gp*y/d**3
    vt = qt*d**3/C
    Phi = b*b/a*(np.arctan(d/a)-np.arctan(b/a)) if a else 1-1/d

    def I(x):
        return np.sum(wt*x)

    W,E,Q = I(d-b),I(C/d-1/b),I(q-a/b)
    m,u = I(C*z*z/d**3),I(z*z/d)
    cs = b*b*u+I(x*z*vt/d)
    c0 = cs+a*a*I(z*z*g*g/(d*C))
    alt = b*b*u+I(2*g*g*d/C-3*Phi)/3
    first = []
    for scale in (a,0.):
        # delta k given by radial and tangential projections
        dp = scale*f*z
        kr = scale*(g*g+f*gp)*y
        kt = scale*f*g/r
        kk = g*kr
        kn = kr*y+kt*(1-y*y)
        sq = kr*kr+kt*kt*(1-y*y)
        dq = -x*qt-z/d+scale*f*qn
        dv = (d**3*dq+a*kk)/C
        ddphi = -x*dv+scale*(dp*z+f*kn)
        dP = -I(dq*z+q*kn)
        dF = -I(z*dv/d)
        ddW = I(C/d**3*dv**2+sq/d-kk*kk/d**3-qt*ddphi)
        first.append(dict(dP=dP,dF=dF,ddW=ddW))
    zeta = .15*b
    W1,P1 = W*np.cosh(zeta),W/b*np.sinh(zeta)
    Q1,E1 = Q+a*(W1-W)/(b*b),E+(W1-W)/(b*b)
    return dict(n=n,a=a,W=W,E=E,Q=Q,m=m,u=u,cs=cs,c0=c0,alt=alt,first=first,
                frozen=1/m,price=b*b/W,old=c0/W**2,read=cs/W**2,same=u/(m*W),
                ratio=W/(b*b*m),inv=Q-a*E,W1=W1,P1=P1,Q1=Q1,E1=E1)


def graph(n,a,rng):
    b = np.sqrt(1-a*a)
    R = np.eye(5)
    R[0,0]=R[4,4]=1/b
    R[0,4]=R[4,0]=-a/b
    eta = np.diag([-1.,1.,1.,1.,1.])

    def change(param):
        zeta = b*param
        boost = np.eye(5,dtype=np.result_type(zeta))
        boost[0,0]=boost[1,1]=np.cosh(zeta)
        boost[0,1]=boost[1,0]=np.sinh(zeta)
        return eta @ R.T @ eta @ boost @ R

    def jets(plane):
        y = np.linalg.solve(plane[:4].T,plane[4])
        d = np.sqrt(1+y[1:]@y[1:]-y[0]**2)
        return np.r_[y,y[0]/d]

    resid = []
    L,K = change(.15),change(-.15)
    step = change(1.e-20j)
    for _ in range(n):
        y = rng.uniform(-.12,.12,4)
        y[0] += a
        v,g = y[0],y[1:]
        d = np.sqrt(1+g @ g-v*v)
        plane = np.vstack((np.eye(4),y))
        diff = np.r_[-(1-a*v)*g[0],a*g*g[0]-np.array([v-a,0.,0.]),-g[0]/d]
        z = L @ plane
        back = K @ np.vstack((np.eye(4),jets(z)[:4]))
        resid.append(max(err(z.T @ eta @ z-plane.T @ eta @ plane),err(jets(back)-jets(plane)),
                         err(jets(step @ plane).imag/1.e-20-diff)))
    return dict(a=a,count=n,err=max(resid))


def tilted(n,R=None,sign=1.):
    r,y,wt,f,g,gp = coords(n)
    a = .6
    b = np.sqrt(1-a*a)
    B,g,gp = f/2,g/2,gp/2
    c,s = np.cos(B),np.sin(B)
    H = s*g
    Hp = c*g*g+s*gp
    psi = sign*H*y
    long = sign*(Hp*y*y+(1-y*y)*H/r)
    if R is None:
        return dict(n=n,first=a/b*np.sum(wt*c*long),square=a/b*np.sum(wt*(H*y)**2),
                    reverse=-a/b*np.sum(wt*c*long))
    G2 = (Hp**2*y*y+H**2/r**2*(1-y*y))/R**2
    G1 = long/R
    P = -a/b*G1
    F = []
    for t in 2*pi*np.arange(24)/24:
        phase = t+psi
        ct = np.cos(phase)
        M2 = (g*ct/R)**2
        M1 = -g*ct*y/R
        dot = -sign*Hp*y*g*ct/R**2
        h = np.sqrt((1+G2)*(1+M2)-dot**2+(a/b)**2*(1+G2))
        K2 = -s*np.sin(phase)
        j = -(G1*((1+M2+(a/b)**2)*c-dot*K2)+M1*((1+G2)*K2-dot*c))/h
        F.append(R*np.sum(wt*(P-a*j)))
    return dict(n=n,R=R,mean=np.mean(F),samples=F)


def compute():
    rng = np.random.default_rng(654)
    return dict(pair=[pair(n,a) for n in mesh for a in rotors],
                graph=[graph(120,a,rng) for a in rotors],
                source=[tilted(n) for n in mesh],sequence=[tilted(96,R) for R in sizes])


def audit(data):
    require([len(data[k]) for k in ('pair','graph','source','sequence')]==[9,3,3,5],'samples')
    checks = []
    for i,a in enumerate(rotors):
        low,mid,x = data['pair'][i::3]
        b2 = 1-a*a
        W,E,Q,m,u,cs,c0 = (x[k] for k in ('W','E','Q','m','u','cs','c0'))
        r0,r1 = x['first']
        require(x['ratio']>=1.5 and abs(x['price']-b2/W)<2e-10,'price')
        var = max(abs(r0['dP']-W),abs(r1['dP']-W),abs(cs-r0['dF']),abs(c0-r1['dF']),
                  abs(r0['ddW']-b2*W),abs(r1['ddW']-c0),abs(x['alt']-cs),
                  abs(W-E+a*Q),abs(Q-a*E+3*a*u))
        require(var<2e-8,'variation')
        if a:
            require(c0>cs>b2*W and x['inv']<0,'order')
        else:
            require(max(abs(c0-W),abs(cs-W),abs(Q))<2e-8,'quiet')
        inv = max(abs(x['W1']**2-b2*x['P1']**2-W**2),
                  abs(x['Q1']-a*x['E1']-x['inv']),abs(x['W1']-x['E1']+a*x['Q1']))
        require(inv<2.e-10 and (not a or x['Q1']>Q),'charge')
        def change(l,r):
            return max(abs(l[k]-r[k]) for k in ('W','E','Q','m','u','cs','c0'))
        fine = change(x,mid)
        require(fine<2.e-7,'grid')
        checks.append(dict(a=a,var=var,inv=inv,coarse=change(low,mid),fine=fine))
    require(all(g['count']>=120 and g['err']<2e-10 for g in data['graph']),'graph')
    last = data['source'][-1]
    goal = last['square']
    require(goal>1.e-5 and abs(goal-last['first'])<2e-8 and abs(goal+last['reverse'])<2.e-8 and
            abs(last['first']-data['source'][-2]['first'])<2e-7,'source')
    rows = [dict(R=x['R'],mean=x['mean'],goal=goal,diff=abs(x['mean']-goal)) for x in data['sequence']]
    require(rows[-1]['diff']<.01*goal and rows[-1]['diff']<.4*rows[-2]['diff']+1e-10,'sequence')
    return dict(rows=checks,sequence=rows)


def mutations(data):
    for key in ('price','first','Q1','graph','source'):
        q = deepcopy(data)
        z = q['pair'][-1]
        if key=='price':
            z[key]=0.
        elif key=='first':
            z[key][0]['dF']=0.
        elif key=='Q1':
            z[key]=z['Q']
        elif key=='graph':
            q[key][1]['err']=1.
        else:
            q[key][-1]['square']=0.
        yield q
