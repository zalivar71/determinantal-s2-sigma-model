from math import sin, cos, sqrt, pi, exp, atan2, hypot, ceil
from copy import deepcopy
import numpy as np

a0, O0, c = .6, -.6, .24
radii = (.4, .8, 1.2)
eta = np.diag([-1., 1., 1., 1.])


def ode(r, f, p, O):
    s = sin(f)
    L = 1/r**2-O**2
    U = 1+L*s*s
    return (1+p*p)*(L*s*cos(f)/U-p*(1/r-s*s/(r**3*U))), r*s*s


def profile(h, O, end):
    d3 = -c**3/12-O**2*c*(1-c*c)/8
    sol = [(0., c, 0.), (c*h+d3*h**3, c+3*d3*h*h, c*c*h**4/4)]
    for i in range(1, round(end/h)):
        r = i*h
        f, p, integral = sol[-1]
        k1, m1 = ode(r, f, p, O)
        p2 = p+h*k1/2
        k2, m2 = ode(r+h/2, f+h*p/2, p2, O)
        p3 = p+h*k2/2
        k3, m3 = ode(r+h/2, f+h*p2/2, p3, O)
        p4 = p+h*k3
        k4, m4 = ode(r+h, f+h*p3, p4, O)
        sol.append((f+h*(p+2*p2+2*p3+p4)/6,
                    p+h*(k1+2*k2+2*k3+k4)/6,
                    integral+h*(m1+2*m2+2*m3+m4)/6))
    return np.array(sol)


def hermite(sol, h, r):
    j = int(r/h)
    t = r/h-j
    f,p,_ = sol[j]
    g,q,_ = sol[j+1]
    d = (g-f)/h
    A, B = 3*d-2*p-q, p+q-2*d
    return f+h*t*(p+t*(A+t*B)), p+t*(2*A+3*t*B)


def direct(r,f,p,O,a,u,phi=0.,z=0.,t=0.):
    gamma = 1/sqrt(1-u**2)
    theta = phi+gamma*O*(t-u*z)
    s = sin(f)
    N = np.array([s*cos(theta), s*sin(theta), cos(f)])
    K = np.array([-N[1],N[0],0.])
    F = np.array([cos(f)*cos(theta),cos(f)*sin(theta),-s])
    # t,r,phi,z with unit spatial directions
    P = np.array([gamma*O*K,p*F,K/r,-gamma*u*O*K])
    g = eta+P @ P.T
    D = -np.linalg.det(g)
    B = sqrt(D)*np.linalg.inv(g)
    U = B @ P
    Pi = -U[0]
    q = K @ Pi
    j = -U[1:]@K
    w = -B[0,0]-a*q-sqrt(1-a*a)
    S = -B[0,1:]
    J = S-a*j
    return w,J,S,q,j,D


def path(sol,h,r,a,u,n,T):
    def rhs(t,X):
        x,y,z = X
        R = hypot(x,y)
        f,p = hermite(sol,h,R)
        w,J,*_ = direct(R,f,p,O0,a,u,atan2(y,x),z,t)
        return np.array([(J[0]*x-J[1]*y)/R,(J[0]*y+J[1]*x)/R,J[2]])/w
    X = np.array([r,0.,0.])
    dt = T/n
    angle = 0.
    for i in range(n):
        t = i*dt
        k = rhs(t,X)
        l = rhs(t+dt/2,X+k*dt/2)
        m = rhs(t+dt/2,X+l*dt/2)
        b = rhs(t+dt,X+m*dt)
        Y = X+(k+2*l+2*m+b)*dt/6
        angle += atan2(X[0]*Y[1]-X[1]*Y[0], X[0]*Y[0]+X[1]*Y[1])
        X = Y
    return dict(r=r,a=a,u=u,T=T,x=X[0],y=X[1],z=X[2],turn=angle/(2*pi),
                expected=-2*pi*u*O0*r*r/sqrt(1-u*u))


def observe(sol,h,r,O,a,u):
    f,p = sol[round(r/h),:2]
    s = sin(f)
    gamma = 1/sqrt(1-u*u)
    ell = sqrt((1+s*s*(1/r**2-O**2))/(1+p*p))
    w,J,S,q,j,D = direct(r,f,p,O,a,u)
    U = gamma*O
    price = (1+s*s/r**2+(U*U-O*O-a*U)*s*s)/ell-sqrt(1-a*a)
    goal = np.array([0.,1/r,-u*U])*s*s/ell
    err = max(abs(q-U*s*s/ell),abs(price-w),abs(D-(ell*(1+p*p))**2),
              np.linalg.norm(j+goal),np.linalg.norm(S+U*goal),np.linalg.norm(J-(a-U)*goal))
    if a==U:
        T = 0.
    else:
        T = 2*pi*r*w/abs(J[1])
        err = max(err,abs(T-2*pi*r*r*ell*price/(abs(a-U)*s*s)),
                  abs(T*abs(J[1])-2*pi*r*w),abs(T*J[2]/w+np.sign(a-U)*2*pi*u*U*r*r))
    return dict(a=a,u=u,r=r,O=O,w=w,S=S[1],J=J[1],D=D,T=T,error=err)


def crossing(r,y,x):
    i = np.flatnonzero(y[:-1]*y[1:]<=0)[0]
    return r[i]+x*(-y[i])/(y[i+1]-y[i])


def trap(y,h):
    return h*(np.sum(y[1:-1])+.5*(y[0]+y[-1]))


def compute():
    out = []
    prev = None
    for level in range(3):
        h,n = .01/2**level,64*2**level
        sol = profile(h,O0,128)
        row = dict(h=h,n=n,paths=[],jets=[],bands=[],disk=[],common=0.)
        if prev is not None:
            row['common'] = np.max(np.abs(sol[::2,:2]-prev[:,:2]))
        prev = sol
        r = np.arange(1,len(sol))*h
        f,p,I = sol[1:].T
        s = np.sin(f)
        L = 1/r**2-O0**2
        U = 1+L*s*s
        ell = np.sqrt(U/(1+p*p))
        row.update(det=np.min(U*(1+p*p)),integral=np.max(abs(1-ell**2-2*O0**2*I/r**2)))
        q = slice(round(.4/h)-1,round(1.2/h))
        row['rank'] = np.min((s*p)[q])
        row['law'] = max(abs(((r*ell*p)[j+1]-(r*ell*p)[j-1])/(2*h)
                             -(r*L*s*np.cos(f)/ell)[j]) for j in [round(x/h)-1 for x in radii])
        end = round(12/h)
        zero = crossing(r[:end],s[:end],h)
        for a in (0.,a0):
            w = (1+s*s/r**2-a*O0*s*s)/ell-sqrt(1-a*a)
            J = (a-O0)*s*s/(r*ell)
            B = r*r*ell*w/(s*s)
            T = 2*pi*B/(a-O0)
            W = 4*pi*trap((r*w)[q],h)
            cut = 2*trap((J*T)[q],h)
            row['bands'].append(dict(a=a,W=W,cut=cut,lo=min(T[q]),hi=max(T[q])))
            for R in (32,64,128):
                stop = round(R/h)
                disk = 2*pi*trap(np.r_[0.,(r*w)[:stop]],h)
                A = R*(1-ell[stop-1]**2)
                row['disk'].append(dict(a=a,R=R,cost=disk,A=A,
                    net=(disk-pi*(1-sqrt(1-a*a))*R*R)/(pi*R),target=A*(1-a/O0)))
        star = crossing(r[:end],B[:end]-6,h)
        f0,p0 = hermite(sol,h,star)
        w0,J0,*_ = direct(star,f0,p0,O0,a0,0.)
        T0 = 2*pi*star*w0/J0[1]
        row.update(star=star,zero=zero,Tstar=T0,lab=2*abs(sin(O0*T0/2)),
                   rel=2*abs(sin((O0-a0)*T0/2)))
        for O in (O0,.3,.6):
            arr = sol if O==O0 else profile(h,O,1.3)
            for x in radii:
                for a,u in ([(0.,0.),(a0,0.),(a0,-.02),(a0,.02)] if O==O0 else [(a0,0.)]):
                    t = observe(arr,h,x,O,a,u)
                    row['jets'].append(t)
                    if O==O0:
                        row['paths'].append(path(arr,h,x,a,u,n,t['T']))
        out.append(row)
    upper = 2*pi*(1+1.2**2*a0*abs(O0)+exp((O0**2+c*c)*1.2**2)/c**2)/abs(O0)
    return dict(levels=out,upper=upper,H=ceil(2*upper+2+6*pi/a0))


def require(x,name):
    if not x:
        raise ValueError(name)


def audit(d):
    rows = []
    prev = None
    require(len(d['levels'])==3,'levels')
    for l in d['levels']:
        J,P,A = l['jets'],l['paths'],l['bands']
        require((len(J),len(P),len(A),len(l['disk']))==(18,12,2,6),'coverage')
        require(l['rank']>0 and l['det']>0 and min(j['D'] for j in J)>0,'domain')
        require(0<l['star']<l['zero']<12,'events')
        alg = max(j['error'] for j in J)
        require(alg<1e-10,'metric')
        for j in J:
            if j['O']==.3:
                require(j['S']<0<j['J'],'opposite')
            elif j['O']==.6:
                require(abs(j['J'])<1e-10 and j['S']<0,'silent')
            else:
                require(min(j['J'],j['S'],j['w'])>0,'same')
        require(all(abs(t['W']-t['cut'])<1e-9 and 0<t['lo']<=t['hi']<d['upper'] for t in A),'cut')
        require(d['H']>max(l['Tstar'],2*d['upper']),'life')
        err = max(max(abs(t['turn']-1),hypot(t['x']-t['r'],t['y']),abs(t['z']-t['expected'])) for t in P)
        change = delta = price = events = 0.
        if prev is not None:
            change = max(abs(t[x]-s[x]) for t,s in zip(P,prev['paths']) for x in ('turn','x','y','z'))
            price = max(abs(t[x]-s[x]) for t,s in zip(A,prev['bands']) for x in ('W','hi'))
            events = max(abs(l[x]-prev[x]) for x in ('star','zero'))
            delta = abs(l['law']-prev['law'])
        rows.append(dict(h=l['h'],n=l['n'],common=l['common'],alg=alg,integral=l['integral'],
                        law=l['law'],delta=delta,err=err,change=change,price=price,events=events))
        prev = l
    for key in ('common','integral'):
        require(rows[2][key]<2e-5 and (rows[2][key]<1e-9 or rows[2][key]<rows[1][key]),key)
    require(max(delta,l['law'])<2e-4 and l['law']<.5*rows[1]['law'],'divergence')
    require(max(events,price,l['lab'],l['rel'])<2e-4,'clock')
    require(max(err,change)<2e-5 and err<.5*rows[1]['err'],'paths')
    return rows


def mutants(d):
    for i in range(5):
        e = deepcopy(d)
        l = e['levels'][-1]
        if i==0:
            l['integral']=.1
        if i==1:
            l['jets'][-6]['J']*=-1
        if i==2:
            l['paths'][0]['turn']=0.
        if i==3:
            l['paths'][-1]['z']=0.
        if i==4:
            l['lab']=1.
        yield e
