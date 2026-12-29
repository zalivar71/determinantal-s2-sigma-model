from pathlib import Path
from copy import deepcopy
import json
import numpy as np
from scipy.special import roots_legendre

pi=np.pi
eta=np.diag([-1.,1.,1.,1.])
steps=(.02,.01,.005,.0025)
mesh=(12,24,48)


def require(ok,key):
    if not ok:
        raise ValueError(key)


def err(x):
    return float(np.max(np.abs(x)))


def norm(x):
    return float(np.linalg.norm(x))


def frame(x):
    y=x/4
    t=y @ y
    s=(1-t)/(1+t)
    v=-2*y/(1+t)
    i,j,k=v
    cross=np.array([[0,-k,j],[k,0,-i],[-j,i,0]])
    return (s*s-v @ v)*np.eye(3)+2*np.outer(v,v)+2*s*cross


def fields(x,l0,slope):
    n,u,m=frame(x).T
    G=np.stack([frame(x+1.e-20j*e).imag/1.e-20 for e in np.eye(3)],axis=2)
    dN,dU=G[:,0,:],G[:,1,:]
    p=(l0+slope*x[1])*u
    C=np.eye(3)+dN @ dN.T
    h=np.sqrt(np.linalg.det(C)+p @ C @ p)
    V=C @ p/h
    X=np.column_stack([V,dN])
    g=eta+X.T @ X
    d=np.sqrt(-np.linalg.det(g))
    T=eta-d*np.linalg.inv(g)
    L=d*np.linalg.inv(C-np.outer(V,V))
    return dict(n=n,u=u,m=m,X=X,dU=dU,L=L @ dN,T=T,mech=max(err(L @ V-p),
                abs(T[0,0]-h+1),err(T[0,1:]+dN.T @ p)))


def point(dx,slope,far=False):
    x=np.array([0.,4.,0.]) if far else np.zeros(3)
    l=3. if far else 1.
    D=fields(x,l,slope)
    n,u,m,X,T=[D[k] for k in ('n','u','m','X','T')]
    div=sum((fields(x+dx*e,l,slope)['L'][:,i]-fields(x-dx*e,l,slope)['L'][:,i])/(2*dx)
            for i,e in enumerate(np.eye(3)))
    Udot=(m @ div/l)*m-(u @ X[:,0])*n
    gamma=m @ np.column_stack([Udot,D['dU']])
    rows=np.stack((u @ X,gamma,m @ X))
    K=np.array([(-1)**i*np.linalg.det(np.delete(rows,i,axis=1)) for i in range(4)])/(16*pi*pi)
    vel=K[1:]/K[0]
    vw=T[0,1:]/T[0,0]
    G=X[:,1:]
    vmin=np.linalg.lstsq(G,-X[:,0],rcond=1.e-12)[0]
    s=1/(1+x @ x/16)
    c=1+s*s
    f=np.sqrt(c/(c+l*l))
    U=u @ G
    theory=-l*f*U/s**2
    normal=np.array([.1,0.,1.])/np.sqrt(1.01)
    flux=normal@(K[1:]-vw*K[0])
    algebra=max(D['mech'],err(vel @ rows[:,1:].T+rows[:,0]),err(vmin-theory),
                err(vw+l*U/(c/f-1)),abs(K[0]-s**3/(16*pi*pi)),err(G @ G.T-s*s*(np.eye(3)-np.outer(n,n))))
    ref=np.sqrt(2/3)*np.array([-slope/3,0.,1.])
    if not far:
        algebra=max(algebra,err(T-fields(x,1.,0.)['T']))
    return dict(dx=dx,far=far,slope=slope,k=K[0],j=K[1:].tolist(),vx=vel[0],vz=vel[2],
                H2=vel @ vel,level=norm(vmin),work=norm(vw),flux=flux,algebra=algebra,
                gamma=gamma[0],speed_error=None if far else err(ref-vel))


def signal(t,theta):
    # At phi=0, rotate e1 by 2t about xi and differentiate Rodrigues' formula.
    X=np.stack([np.cos(theta),np.sin(theta),np.zeros_like(theta)],axis=-1)
    Y=np.stack([-np.sin(theta),np.cos(theta),np.zeros_like(theta)],axis=-1)
    Z=np.stack([np.zeros_like(theta),np.zeros_like(theta),np.sin(theta)],axis=-1)
    u=np.array([1.,0.,0.])
    c=np.cos(2*t)[...,None]
    s=np.sin(2*t)[...,None]
    a=X[...,0:1]
    N=u*c+X*a*(1-c)+np.cross(X,u)*s
    V=-2*u*s+2*X*a*s+2*np.cross(X,u)*c
    def entry(v):
        G=(v*a+X*v[...,0:1])*(1-c)+np.cross(v,u)*s
        return np.sum(N*np.cross(V,G),axis=-1)
    return np.stack((entry(Y),entry(Z)),axis=-1)


def integration(n):
    x,w=roots_legendre(n)
    r=np.tan(pi*(1+x)/4)
    H=np.sum(w*pi/4*64*r*r/(1+r*r)**2)/(4*pi)
    t=pi*(1+x[:,None])/2
    theta=t.T
    wt=pi*w/2
    E=signal(t,theta)
    ref=np.stack((-4*np.sin(t)**2*np.sin(theta),4*np.sin(t)*np.cos(t)*np.sin(theta)**2),axis=-1)
    def read(back):
        z=signal(pi-t,theta) if back else E
        p=np.zeros_like(z)
        for i in range(n):
            ti=t*(x[i]+1)/2
            p+=signal(pi-ti if back else ti,theta)*w[i]*t[...,None]/2
        area=p[...,0]*z[...,1]-p[...,1]*z[...,0]
        return -(wt @ area @ wt)/(8*pi),np.einsum('t,tij->ij',wt,z)
    forward,a=read(False)
    reverse,b=read(True)
    mag=np.sqrt(E[...,0]**2+E[...,1]**2/np.sin(theta)**2)
    bound=2*pi*np.sum(wt*np.sin(theta[0])*(wt @ mag)**2)/(32*pi**2)
    volume=-2*pi*np.sum(wt[:,None]*wt[None,:]*8*np.sin(t)**2*np.sin(theta))/(16*pi*pi)
    return dict(n=n,H=H,forward=forward,reverse=reverse,E=err(E-ref),same=err(a-b),bound=bound,volume=volume)


def balance(a,rng):
    low=1.e100
    identity=0.
    flow=0.
    for _ in range(256):
        G=rng.uniform(-2,2,(2,3))
        p=rng.uniform(-2,2,2)
        A=np.array([a*rng.random(),0.])
        C=np.eye(2)+G @ G.T
        h=np.sqrt(np.linalg.det(C)+p @ C @ p)
        V=C @ p/h
        M=C-np.outer(V,V)
        d=np.sqrt(np.linalg.det(M))
        L=d*np.linalg.inv(M)
        w=h-A @ p-np.sqrt(1-a*a)
        J=-G.T @ L@(V-A)
        E=(V-A)[0]*G[1]-(V-A)[1]*G[0]
        B=np.cross(G[0],G[1])
        S=-G.T @ p
        left=norm(p-h*A)**2+norm(G)**2+B @ B+S @ S
        right=2*h*w-(np.sqrt(1-a*a)*h-1)**2-h*h*(a*a-A @ A)
        low=min(low,w-norm(E),w-norm(B))
        identity=max(identity,abs(left-right),err(L @ V-p),err(J-S-G.T @ L @ A),abs(w-(d+V @ p-A @ p-np.sqrt(1-a*a))))
        nu=rng.normal(size=3)
        nu/=norm(nu)
        speed=nu @ J/w
        flow=max(flow,abs(nu @ J-speed*w),abs(nu@(J-.5*speed*w*nu)-.5*nu @ J))
    return dict(a=a,n=256,margin=low,identity=identity,flow=flow)


def compute():
    rng=np.random.default_rng(657)
    return dict(points=[point(h,s) for h in steps for s in (0.,3.,-3.)],
                far=point(steps[-1],0.,True),wall=[integration(n) for n in mesh],
                budgets=[balance(a,rng) for a in (0.,.6,.9)])


def audit(d):
    require([len(d[k]) for k in ('points','wall','budgets')]==[12,3,3],'count')
    p,u,v=d['points'][-3:]
    far=d['far']
    require(p['H2']<.95 and p['flux']>1.e-5 and abs(p['vz']-np.sqrt(2/3))<2.e-4,'work')
    require(min(u['H2'],v['H2'])>1.05 and u['vx']<0<v['vx'],'slope')
    require(far['level']>1.1,'far')
    require(max(x['algebra'] for x in d['points']+[far])<2.e-10,'tensor')
    errors=[max(x['speed_error'] for x in d['points'][i:i+3]) for i in range(0,12,3)]
    ratio=errors[-1]/max(errors[-2],1.e-12)
    require(errors[-1]<2e-4 and ratio<.35,'grid')
    a,b=d['wall'][-2:]
    require(max(abs(b['H']-1),abs(b['volume']+1),abs(b['forward']+1),abs(b['reverse']-1),
                b['same'],b['E'])<2e-10 and b['bound']>1,'order')
    change=max(abs(b[k]-a[k]) for k in ('H','volume','forward','reverse','same','E'))
    require(change<2.e-9,'wall grid')
    require(all(x['n']==256 and x['margin']>=-2e-11 and max(x['identity'],x['flow'])<2e-11
                for x in d['budgets']),'bound')
    return dict(speed_errors=errors,ratio=ratio,wall_change=change)


def mutations(data):
    for k in ('work','slope','far','order','bound'):
        q=deepcopy(data)
        if k=='work':
            q['points'][-3]['vz']=q['points'][-3]['work']
        if k=='slope':
            q['points'][-2]['vx']=0.
        if k=='far':
            q['far']['level']=1.
        if k=='order':
            q['wall'][-1]['reverse']=q['wall'][-1]['forward']
        if k=='bound':
            q['budgets'][0]['margin']=-.1
        yield q
