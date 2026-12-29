from copy import deepcopy
from itertools import product
from math import pi, sqrt, sin
from pathlib import Path
import json
import numpy as np
from scipy.integrate import simpson

folder = Path(__file__).resolve().parents[1]
n,k,q = 5,.4,3
eta = np.array([1]*6+[-1]*2)
xi = np.array([1]*3+[-1]*3+[1,-1])
sizes = (512,1024,2048,4096,8192)
steps = (1.e-4,5.e-5)


def require(ok,name):
    if not ok:
        raise ValueError(name)


def words():
    pairs = set()
    for x in product((-1,1),repeat=8):
        a,b,c = eta.mean(),np.mean(x),np.mean(eta*x)
        for u,v in product((-1,1),repeat=2):
            require(2*(1+u*a+v*b+u*v*c)==np.sum((eta==u)&(np.array(x)==v)),'counts')
        pairs.add((float(b),float(c)))
    return dict(pairs=sorted([list(p) for p in pairs]),M=int(q*sum(eta)),
                zero=[int(sum(xi)),int(sum(eta*xi))])


def bump(x):
    return np.exp(1-1/np.maximum(1-x*x,1.e-20))


def axial(N):
    s = np.linspace(-.5,.5,N+1)
    def avg(a):
        return simpson(a,x=s,axis=-1)
    a = 8*abs(s)-1
    f = k/(1+np.exp(np.clip(1/np.maximum(1-a,1.e-20)-1/np.maximum(a,1.e-20),-600,600)))
    D0 = 2*pi*q/avg(f)
    ell = sqrt(n**3*sin(pi/n)/(pi*avg(f*f)))
    C = 4*pi**2*ell**2/(n*n*sin(pi/n))
    h = np.array([bump((abs(s)-t)/.01) for t in (.16,.21)])
    masses = avg(h)
    M = np.array([-avg(h)/4,avg(f*h)/2])/masses
    def sums(u,v):
        ff = np.tile(f,(8,1))
        ff[0] += u*h[0]+v*h[1]
        ff[3] -= u*h[0]+v*h[1]
        mod = 1+.02*bump(32*s)
        return np.array([-np.mean(xi*avg(ff*mod)),np.mean(xi*eta*avg(ff*ff*mod))])
    cols = np.array([(sums(u,v)-sums(-u,-v))/.02 for u,v in [(.01,0),(0,.01)]]).T
    det = float(np.linalg.det(M))
    err = max(abs((cols/masses-M).ravel()))
    return dict(N=N,D0=D0,ell=ell,C=C,mean2=avg(f*f),det=det,masses=masses.tolist(),
                matrix=M.tolist(),err=err,zero=max(abs(sums(0.,0.))),diff=sums(.01,-.01).tolist())


def local(N,ell,step):
    r = np.linspace(0.,5*ell,N+1)
    u = r/ell
    S = 2*u**n/(1+u**(2*n))
    a = n*2*u**(n-1)/(ell*(1+u**(2*n)))
    g = a*a
    Z = k*S
    P = -Z
    W = 1+Z**2/(1+g)
    def integ(v):
        return 2*pi*simpson(v*r,x=r)
    def speed(t):
        h = np.sqrt((1+g)*(1+g+Z*Z)+(1+g+Z*Z)*(P*(1+t))**2)
        return (1+g+Z*Z)*P*(1+t)/h
    G = integ(P*P/W)
    Gfd = integ(P*(speed(step)-speed(-step))/(2*step))
    def trace(v,z,t):
        b = 1+g+z*z-(v+t*P/W)**2
        d = np.sqrt((1+g)*b)
        return d*g*(1/(1+g)+1/b)+2*(1-d)
    def deriv(v,z):
        return integ((trace(v,z,step)-trace(v,z,-step))/(2*step))
    # One physical longitudinal slope. Integrate in normal disk and retain J.
    alpha = np.arange(64)*2*pi/64
    J = 1+.07*u[:,None]*np.cos(alpha)
    K = S[:,None]
    def disk(v):
        return integ(np.mean(v,axis=1))
    C = integ(S*S)
    zz = k*K/J
    pp = -1.02*zz
    Q = disk(J*K*pp)
    L = disk(-J**2*zz*pp)
    wrong = disk(-J*zz*pp)
    err = max(abs(Q+1.02*k*C),abs(L-1.02*k*k*C))/(1+C)
    return dict(N=N,h=step,G=G,Gfd=Gfd,active=deriv(P,Z),still=deriv(0.,0.),
                Q=Q,L=L,wrong=wrong,weight=err,Cdisk=C)


def point():
    worst = mech = 0.
    for ang in [.2,.8,2.1]:
        a = .55
        X = -a*np.array([[np.cos(ang),np.sin(ang)],[-np.sin(ang),np.cos(ang)]])
        K = np.array([0.,.9])
        J = 1+.19*np.cos(ang)
        base = None
        for e,v in product((-1,1),repeat=2):
            G = np.column_stack((X,e*k*K/J))
            P = -v*1.02*k*K/J
            C = np.eye(2)+G @ G.T
            h = sqrt(np.linalg.det(C)+P @ C @ P)
            vel = C @ P/h
            M = C-np.outer(vel,vel)
            d = sqrt(np.linalg.det(M))
            lam = d*np.linalg.inv(M)
            T = G.T @ lam @ G+(1-d)*np.eye(3)
            mech = max(mech,max(abs(lam @ vel-P)),abs(h-(d+vel @ P)))
            row = np.array([h-1,T[2,2],T[0,0]+T[1,1],e*v*(-G[:,2]@P),v*(K @ P)])
            if base is None:
                base = row
            worst = max(worst,max(abs(row-base)))
    return dict(sign=worst,mech=mech)


def compute():
    rows = [axial(N) for N in sizes]
    return dict(words=words(),axial=rows,local=[local(r['N'],r['ell'],h) for r in rows[:2] for h in steps],
                point=point())


def audit(data):
    w = data['words']
    require(w['zero']==[0,0] and w['M']==12 and [0.,0.] in w['pairs'] and len(w['pairs'])==21,'sums')
    a,b = data['axial'][-2:]
    err = max(abs(a[t]-b[t])/(1+abs(b[t])) for t in ['D0','ell','C','mean2','det'])
    require(all(abs(r['det'])>.001 and r['err']<1.e-5 and r['zero']<1.e-10
                for r in data["axial"]) and err<1.e-5,'rank')
    loc = data['local']
    require(all(r['weight']<1.e-5 and abs(r['wrong']-r['L'])>.001 for r in loc),'weight')
    trace = max(max(abs(r['Gfd']-r['G']),abs(r['active']-2*r['G']),abs(r['still']))/(1+r['G'])
                for r in loc)
    radial = max(abs(loc[1][x]-loc[3][x])/(1+abs(loc[3][x])) for x in ('G','Q','L','Cdisk'))
    require(trace<1.e-5 and radial<1.e-5 and all(r['G']>0 for r in loc),'trace')
    require(max(data['point'].values())<1.e-10,'work')
    return dict(axial=err,radial=radial,trace=trace)


def mutations(data):
    for i in range(5):
        d = deepcopy(data)
        if i==0:
            d['words']['zero'][0]=2
        elif i==1:
            d['axial'][0]['det']=0
        elif i==2:
            d['local'][0]['weight']=1
        elif i==3:
            d['local'][0]['active']=d['local'][0]['still']
        else:
            d['point']['sign']=1
        yield d
