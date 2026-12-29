from pathlib import Path
from copy import deepcopy
import json
import numpy as np
from scipy.special import roots_legendre

pi = np.pi
meshes = (48,96,192)
rotors = (0.,.6)
amplitudes = (0.,.2,.4,.8)


def require(ok,key):
    if not ok:
        raise ValueError(key)


def err(x):
    return float(np.max(np.abs(x)))


def smooth(x):
    A,B = np.exp(-1/x),np.exp(-1/(1-x))
    H = A/(A+B)
    return H,H*(1-H)*(1/x**2+1/(1-x)**2)


def bump(x):
    return np.exp(1-1/(4*x*(1-x)))


def phase(s):
    z = np.exp(-s/(1-s))
    return 1-z,z/(1-s)**2


def direct(gr,gp,f,p,l,a):
    # Tangent axes f, phi. Orthogonal spatial gradients along n and transverse.
    b = np.sqrt(1-a*a)
    C1,C2 = 1+gr*gr,1+gp*gp
    h = np.sqrt(C1*C2+C1*p*p+C2*l*l)
    v1,v2 = C1*p/h,C2*l/h
    m1,m2,m12 = C1-v1*v1,C2-v2*v2,-v1*v2
    D = m1*m2-m12*m12
    d = np.sqrt(D)
    t11,t22,t12 = m2/d,m1/d,-m12/d
    p2,l2 = t11*v1+t12*v2,t12*v1+t22*v2
    cf = np.cos(f)
    q = cf*l2
    S = -gr*p2
    J = -gr*(t11*v1+t12*(v2-a*cf))
    j = -gr*t12*cf
    test = max(err(p-p2),err(l-l2),err(h*d-C1*C2),err(h-d-v1*p2-v2*l2),err(J-S+a*j))
    return dict(S=S,h=h,w=h-a*q-b,J=J,q=q,D=D.min(),test=test)


def ball(n,a,lam):
    y,w = roots_legendre(n)
    v = y[None,:]
    r = 1+(y[:,None]+1)/2
    H,Hr = smooth(r-1)
    f,fr,A = .7*(H-1),.7*Hr,.65*bump(r-1)
    b = np.sqrt(1-a*a)
    c = a*np.cos(f)
    d,C = 1-c*c,1+fr*fr
    B = np.sqrt(d*(C+A*A))
    t = c*A/np.sqrt(C+A*A)
    s = lam*(5*v**3-3*v)/2
    p = A/np.sqrt(C)*np.sqrt(1-s*s)
    wt = pi*r*r*w[:,None]*w[None,:]
    c0 = a*np.cos(.7)
    h0 = 1/np.sqrt(1-c0*c0)
    vol = 4*pi/3
    def integrate(z):
        return np.sum(wt*z)
    both = []
    fields = []
    for side in (1,-1):
        l = c*B/d+side*A*s/np.sqrt(d)
        j = direct(fr,0.,f,p,l,a)
        fields.append(j)
        test = max(j['test'],err(j['h']-B/d*(1+side*t*s)),err(j['w']-B+b),
                   err(j['J']-d*j['S']/(1+side*t*s)))
        E = integrate(j['h']-1/b)+vol*(h0-1/b)
        W = integrate(j['w'])+vol*(1/h0-b)
        Qx = -integrate(l*np.sin(f))+vol*c0*h0*np.sin(.7)
        Qy = -integrate(p)
        Qz = integrate(j['q']-a/b)+vol*(np.cos(.7)*c0*h0-a/b)
        F = integrate(j['J']*v)
        both.append(dict(E=E,W=W,Qx=Qx,Qy=Qy,Qz=Qz,P=integrate(j['S']*v),L=0.,
                         D0=integrate(r*v*(j['h']-1/b)),F=F,speed=F/W,
                         test=test,D=j['D']))
    g = np.sum(wt*d*fr*p*t*v*s/(1-(t*s)**2),axis=1)
    goal = np.sum(g)
    roll = []
    if a and lam:
        u = np.r_[0.,np.cumsum(g/goal)]
        for angle in (0.,pi/3,pi/2,pi):
            xy = goal*np.sin(angle)*np.sum(np.diff(np.exp(2j*pi*u))/(2j*pi))
            z = goal*np.cos(angle)*np.sum(np.diff(u))
            roll.append(dict(angle=angle,x=xy.real,y=xy.imag,z=z,
                             error=abs(xy)+abs(z-both[0]['F']*np.cos(angle))))
    return dict(n=n,a=a,lam=lam,t2=np.max(t*t),pair=both,goal=goal,roll=roll,
                point=max(err(fields[0][key]-fields[1][key]) for key in ('S','w')))


def exterior(y,w,a):
    b = np.sqrt(1-a*a)
    u,du = (y[:,None]+1)/2,w[:,None]/2
    v,dv = u.T,du.T
    # r<2, s<1 and |z|>1. Integrate both signs of z.
    s = u
    zmax = np.sqrt(4-s)
    z = 1+(zmax-1)*v
    f = .15*z*z
    gs = 2*np.sqrt(s)*2*pi*phase(s)[1]*np.cos(f)
    h = np.sqrt((1+(.3*z)**2)*(1+gs**2))
    E = np.sum(2*pi*du*dv*(zmax-1)*(h-1/b))
    # r<2 and s>1
    z = np.sqrt(3.)*u
    E += np.sum(2*pi*np.sqrt(3.)*du*(3-z*z)*(np.sqrt(1+(.3*z)**2)-1/b))
    # 2<r<3, split at s=1. Use cosine of polar angle.
    r = 2+u
    H,Hp = smooth(u)
    chi,cp = 1-H,-Hp
    m = np.sqrt(1-r**(-2))
    for lo,span in ((0.,m),(m,1-m)):
        t = lo+span*v
        z,rho = r*t,r*np.sqrt(1-t*t)
        if np.isscalar(lo):
            ph,ps = 2*pi,0.
        else:
            val,der = phase(rho**2)
            ph,ps = 2*pi*val,2*pi*der
        f = .15*z*z*chi
        fr = .15*z*z*cp*rho/r
        fz = .3*z*chi+.15*z*z*cp*t
        gr = np.cos(f)*(ph*cp*rho/r+2*rho*ps*chi)
        gz = np.cos(f)*ph*cp*t
        h = np.sqrt(1+fr**2+fz**2+gr**2+gz**2+(fr*gz-fz*gr)**2)
        E += np.sum(4*pi*r*r*du*dv*span*(h-1/b))
    # Q of sphere r<3 before adding physical inner vector of U
    Q = -4*pi*9*a/b
    W = E-a*(-a/b)*(4*pi*9-2*pi)
    r = 3+2*u
    wt = 8*pi*r*r*du
    xi = smooth(u)[0]
    c = (4*pi*9+np.sum(wt*(1-xi)))/np.sum(wt*bump(u))
    l = a/b*(xi+c*bump(u))
    h = np.sqrt(1+l*l)
    return dict(E=E+np.sum(wt*(h-1/b)),W=W+np.sum(wt*(h-a*l-b)),
                Q=Q+np.sum(wt*(l-a/b)),c=c)


def cylinder(n,a):
    y,w = roots_legendre(n)
    s,ds = (1+y[:,None])/2,w[:,None]/2
    z = y[None,:]
    wt = pi*ds*w[None,:]
    b = np.sqrt(1-a*a)
    val,der = phase(s)
    f,fr = .15*z*z,.3*z
    p = .5*der*bump((z+1)/2)
    l = p*fr
    ex = exterior(y,w,a)
    def integrate(x):
        return np.sum(wt*x)
    def internal(side,angle):
        vec = np.exp(1j*angle*val)
        return -integrate(vec*(l*np.sin(f)+side*1j*p))
    fields,both = [],[]
    for side in (1,-1):
        gp = 2*np.sqrt(s)*2*pi*der*np.cos(f)
        j = direct(fr,gp,f,side*p,l,a)
        fields.append(j)
        Q = internal(side,2*pi)
        F = integrate(j['J'])
        W = integrate(j['w'])+ex['W']
        both.append(dict(E=integrate(j['h']-1/b)+ex['E'],W=W,
                         Qx=Q.real,Qy=Q.imag,Qz=integrate(j['q'])+ex['Q'],
                         P=integrate(j['S']),L=0.,D0=integrate(z*(j['h']-1/b)),
                         F=F,speed=F/W,D=j['D'],test=j['test']))
    goal = a*integrate(p*p*fr*fr*np.cos(f)/fields[0]['h'])
    return dict(n=n,a=a,pair=both,goal=goal,out=ex,
                half=abs(internal(1,pi)-internal(-1,pi)),
                point=max(err(fields[0][key]-fields[1][key]) for key in ('h','q','w')))


def compute():
    return dict(ball=[ball(n,a,l) for n in meshes for a in rotors for l in amplitudes],
                cylinder=[cylinder(n,a) for n in meshes for a in rotors])


def audit(data):
    rows = []
    for key in ('ball','cylinder'):
        items = data[key]
        step = 8 if key=='ball' else 2
        require(len(items)==3*step,'samples')
        for i,z in enumerate(items[-step:]):
            o = items[step+i]
            left,right = z['pair']
            point = max(z['point'],left['test'],right['test'])
            require(point<1.e-10 and min(left['D'],right['D'])>0,'point')
            sums = max(abs(left[k]-right[k]) for k in ('E','W','Qx','Qy','Qz','P','L','D0'))
            for v in (left,right):
                sums = max(sums,abs(v['E']-z['a']*v['Qz']-v['W']),abs(v['P']),abs(v['L']),abs(v['D0']))
                if key=='cylinder':
                    sums = max(sums,abs(v['Qx']),abs(v['Qy']),abs(v['Qz']))
            require(sums<2.e-8,'sums')
            if not z['a'] or z.get('lam')==0.:
                require(max(abs(left['F']),abs(right['F']))<2.e-8,'quiet')
            elif key=='ball':
                require(z['t2']<.25 and left['F']<0<right['F'] and
                        (z['lam']<.8 or abs(left['F'])>1.e-7),'sign')
                require(max(x['error'] for x in z['roll'])<1.e-9,'roll')
            else:
                require(left['F']>1.e-6 and right['F']<0,'sign')
            if key=='cylinder':
                require(z['half']>.01,'turn')
            require(max(abs(left['F']-z['goal']),abs(right['F']+z['goal']))<1e-10,'flux')
            def change(x,y):
                return max(abs(v[k]-u[k]) for v,u in zip(x['pair'],y['pair'])
                           for k in ('E','W','Qx','Qy','Qz','F','speed'))
            fine = change(z,o)
            require(fine<2.e-6,'grid')
            rows.append(dict(kind=1 if key=='ball' else 2,a=z['a'],lam=z.get('lam',0.),
                             point=point,sums=sums,coarse=change(o,items[i]),fine=fine))
    return dict(rows=rows)


def mutations(data):
    for key in ('point','Qx','F','half','quiet'):
        case = deepcopy(data)
        z = case['cylinder'][-1]
        if key in ('point','half'):
            z[key] = 1. if key=='point' else 0.
        elif key=='quiet':
            case['cylinder'][-2]['pair'][0]['F'] = 1.
        else:
            z['pair'][0][key] = 1. if key=='Qx' else -1.
        yield case
