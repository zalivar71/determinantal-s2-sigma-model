from pathlib import Path
import math
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
a=.6
b=.8
v0=.2


def encode(data):
    return json.dumps(data,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n'


def shoot(r,v,dt):
    m = float(abs(r)<1)
    h0 = math.sqrt(1-v0*v0)
    wp = b/math.sqrt(1-r*r) if m else b
    kp = r*wp/b
    ki,wi = (kp+v0*wp/b)/h0,(wp+b*v0*kp)/h0
    h = math.sqrt(1-v*v)
    scale = a/(b*h)
    u = b*v

    def rates(x,k):
        th = math.tanh(scale*x)
        f = a*a*(1-th*th)
        w = math.sqrt((b*k)**2+(b*b+f)*m*m)
        return b*b*k/w-u,m*m*scale*f*th/w,w

    x = -math.copysign(12/scale,r)
    start,k = x,ki
    dx,_,w = rates(x,k)
    nu = w-u*k
    turn = 0
    prev = dx
    err = 0.
    for i in range(1,int(250/dt)+1):
        a1,b1,_ = rates(x,k)
        a2,b2,_ = rates(x+dt*a1/2,k+dt*b1/2)
        a3,b3,_ = rates(x+dt*a2/2,k+dt*b2/2)
        a4,b4,_ = rates(x+dt*a3,k+dt*b3)
        x += dt*(a1+2*a2+2*a3+a4)/6
        k += dt*(b1+2*b2+2*b3+b4)/6
        vel,_,w = rates(x,k)
        err = max(err,abs(w-u*k-nu))
        turn += int(vel*prev<0)
        prev = vel
        if abs(x)>=abs(start):
            break
    else:
        raise ValueError('no exit')
    imp = ki-k
    delta = wi-w
    expected = 2*(ki-v*wi/b)/h**2 if (wi-u*ki)/h<m else 0.
    ep,em = (delta/b**2+imp/b)/2,(delta/b**2-imp/b)/2
    table = [[-delta,-imp,-delta/b**2,-imp,-a*delta/b**2],
             [delta,imp,0.,0.,-delta/a],
             [0.,0.,ep,b*ep,ep/a],[0.,0.,em,-b*em,em/a]]
    return dict(r=r,v=v,dt=dt,ki=ki,wi=wi,ko=k,wo=w,expect=expected,imp=imp,
                delta=delta,nu_error=err,turn=turn,table=table,
                time=dt*i,free=2*abs(start/dx),speed=-b*b*h*imp/(2*a))


def read(dv):
    h = math.sqrt(1-v0*v0)
    y = np.linspace(-18,18,2401)
    weights = np.ones_like(y)
    weights[1:-1:2]=4
    weights[2:-1:2]=2
    weights *= (y[1]-y[0])/3
    def measure(v,t):
        hh = math.sqrt(1-v*v)
        T,X = (t+v0*y)/h,(y+v0*t)/h
        j = (X-v*T)/hh
        s,c = 1/np.cosh(j),np.tanh(j)
        # components before the common rotation by T
        n = np.stack([0*s+v,hh*c,hh*s],axis=1)
        nt = np.stack([-hh*c,v*c*c,v*s*c],axis=1)
        nx = np.stack([0*s,s*s,-s*c],axis=1)
        l,r = nt-nx,nt+nx
        angle = np.unwrap(np.arctan2(np.sum(n*np.cross(l,r),axis=1),np.sum(l*r,axis=1)))/2
        q = a/b*np.cross(n,nt)[:,2]
        ph = np.arctan2(n[:,1],n[:,0])
        # independent energy on an equal-time slice in j
        sf,cf = 1/np.cosh(y),np.tanh(y)
        nf = np.stack([0*sf+v,hh*cf,hh*sf],axis=1)
        ntf = np.stack([-hh*cf,v*cf*cf,v*sf*cf],axis=1)
        qflat = a/b*np.cross(nf,ntf)[:,2]
        work = b*hh/a*(weights@(a*(a/b-qflat)))
        return float(-.5*(weights@(angle/np.cosh(y)))),float((ph[-1]-ph[0])*a/b),float(work),float(np.max(abs(q-a/b*c**2)))

    def diff(t):
        plus,minus=measure(v0+dv,t),measure(v0-dv,t)
        return [(x-z)/(2*dv) for x,z in zip(plus,minus)]
    first,last = diff(-1),diff(1)
    return dict(dv=dv,du=b*h*h*(last[0]-first[0])/2,dp=first[1],dw=first[2],
                local=measure(v0+dv,1)[-1])


def stresses():
    rng = np.random.default_rng(696)
    err = 0.
    for _ in range(96):
        g=rng.normal(size=(2,3))
        pi=rng.normal(size=2)
        C=np.eye(2)+g @ g.T
        H=math.sqrt(np.linalg.det(C)+pi @ C @ pi)
        V=C @ pi/H
        B=C-np.outer(V,V)
        d=math.sqrt(np.linalg.det(B))
        stress=1-d+d*g[:,0]@np.linalg.solve(B,g[:,0])
        err=max(err,abs(H*stress-H+np.linalg.det(np.eye(2)+g[:,1:]@g[:,1:].T)-(pi @ g[:,0])**2))
    pol=[]
    for chi,psi in [(1.,0.),(0.,1.),(.6,.8)]:
        k,m=.7,1.1
        w=b*math.hypot(k,m)
        speed=b*b*k/w
        H1=-a*w*psi/b**3
        P1=-a*k*psi/b
        W=(w**2+b*b*(k*k+m*m))*(chi**2+psi**2/b**2)/(2*b)
        Z=b*(P1**2-b**2*H1**2-m*m*(chi**2+psi**2))
        pol.append(dict(chi=chi,psi=psi,w=W,z=Z,ratio=Z/(speed**2-b**2)/W))
    return dict(tensor=float(err),pol=pol)


def compute():
    return dict(rays=[shoot(r,v0,dt) for dt in (.04,.02) for r in (.35,-.35,.8,1.)],
                perturb=[shoot(r,v0+dv,.02) for dv in (-.001,.001) for r in (.35,-.35)],
                read=[read(d) for d in (.001,.0005)],stress=stresses())
