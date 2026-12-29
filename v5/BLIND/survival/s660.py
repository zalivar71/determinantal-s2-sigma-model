from pathlib import Path
from copy import deepcopy
import json
import numpy as np
from scipy.integrate import simpson, cumulative_simpson
from scipy.interpolate import CubicSpline

pi=np.pi
h0=32.
grids=(128,256,512)
sizes=(32,64,128)
widths=(1.,2.)
turns=(1,-1)
amplitude=.1


def require(ok,key):
    if not ok:
        raise ValueError(key)


def angle(x):
    d=np.maximum(1-x*x,1e-12)
    z=np.tanh(x/d)
    return pi*(1+z),pi*(1-z*z)*(1+x*x)/(d*d)


def integrate(x,v):
    return simpson(x,x=v,axis=-1)


def primitive(x,v):
    return cumulative_simpson(x,x=v,axis=-1,initial=0.)


def profile(h,n,j):
    v=np.arange(4*n+1)/n
    th,speed=angle(v-2.)
    b=np.sqrt(1-(speed/h)**2)
    a=h*integrate(1-b,v)
    da=integrate(1-1/b,v)
    z=h*primitive(b,v)
    r=(h*v+z)/2
    r=np.r_[-r[:0:-1],r]+a/2
    psi=j*(pi+np.r_[-th[:0:-1],th]/2)
    rv=h*(1+b)/2
    phir=j*speed/(2*rv)
    ef=integrate(phir[::-1]**2*rv[::-1],-v[::-1])
    eb=integrate(phir**2*rv,v)
    w=integrate((1/b-1)*h*b,v)
    circ=2*integrate(phir*rv,v)
    rh=(v+primitive(1/b,v))/2
    mass=integrate(phir**2*rv*((rh+da/2)**2+(rh-da/2)**2),v)
    return r,psi,dict(a=a,da=da,B=min(b),front=ef,back=eb,w=w,angle=circ,mass=mass)


def response(n,j):
    _,_,base=profile(h0,n,j)
    delta=h0/n
    grid=h0*np.arange(-4*n,4*n+1)/n
    def read(h):
        r,phi,data=profile(h,n,j)
        return np.array([CubicSpline(r,phi)(grid+shift) for shift in (0,data['a']/2)])
    dv=(read(h0+delta)-read(h0-delta))/(2*delta)
    k,wrong=integrate(dv,grid)
    m=integrate(dv[0]**2,grid)
    pred=-pi*j*base['da']
    v=np.arange(n+1)/n
    t,dt=angle(2*v-1)
    beta=pi-t/2
    degree=-integrate(np.sin(beta)*dt,v)/2
    hopf=-2/pi*degree*integrate(np.sin(t*j/2)**2*j*dt,v)
    return dict(n=n,j=j,**base,K=k,pred=pred,missing=wrong,pressure=2*k*k,
                error=abs(k/pred-1),M=m,merr=abs(m/base['mass']-1),degree=degree,H=hopf)


def disks(n,b):
    rad=b*np.arange(n+1)/n
    s=(rad/b)**2
    u=1/np.maximum(1-s,1e-10)
    e=np.exp(-s*u)
    g=e*(1-s*u**2)
    gs=e*(-2*u**2+s*(u**4-2*u**3))
    gss=e*(3*(u**4-2*u**3)+s*(-u**6+6*u**5-6*u**4))
    a0=profile(h0,n,1)[2]['a']
    eta=amplitude*a0
    target=a0+eta*g
    grad=eta*2*rad*gs/b**2
    lap=eta*4*(gs+s*gss)/b**2
    def area(x):
        return 2*pi*integrate(x*rad,rad)
    v=1+np.arange(2*n+1)/n
    _,speed=angle(v-2)
    def cost(h):
        return h*integrate(1-np.sqrt(1-(speed/h[:,None])**2),v)
    lo=np.full_like(rad,.7*h0)
    hi=np.full_like(rad,1.4*h0)
    require(np.all(cost(lo)>target) and np.all(cost(hi)<target),'bracket')
    for _ in range(48):
        h=(lo+hi)/2
        mask=cost(h)>target
        lo=np.where(mask,h,lo)
        hi=np.where(mask,hi,h)
    h=(lo+hi)/2
    root=np.max(np.abs(cost(h)-target))
    B=np.sqrt(1-(speed/h[:,None])**2)
    da=integrate(1-1/B,v)
    rh=(v+1+primitive(1/B,v))/2
    rv=h[:,None]*(1+B)/2
    phir=speed/(2*rv)
    total=0.
    gaps=np.zeros(len(sizes))
    for sign in (-1,1):
        phia=-phir*(sign*rh+da[:,None]/2)/da[:,None]
        gy=phia*grad[:,None]
        total+=.5*area(integrate(rv*gy**2,v))
        for i,L in enumerate(sizes):
            d=np.sqrt(1+(gy/L)**2)
            pi0=phir/d
            energy=d-1+phir*pi0
            flux=phir*pi0
            gaps[i]+=L**2*area(integrate(rv*(energy-flux),v))
    return dict(n=n,b=b,root=root,mean=area(cost(h)-a0),B=total,C=area((pi*lap/4)**2),
                gap=gaps.tolist(),err=np.abs(gaps/total-1).tolist())


def jet():
    G=np.array([[.4,-.7,.2],[.6,.25,-.8]])
    a=G[:,2]
    C=np.eye(2)+G @ G.T
    Q=C-np.outer(a,a)
    d=np.sqrt(np.linalg.det(Q))
    p=-d*np.linalg.solve(Q,a)
    def gap(x):
        return np.sqrt(np.linalg.det(C)+x @ C @ x)-1+x @ a
    J=np.column_stack((-a,G))
    g=np.diag([-1.,1.,1.,1.])+J.T @ J
    exact=np.sqrt(-np.linalg.det(g))-1
    return dict(gap=gap(p),direct=exact,bound=d-1,area=abs(np.linalg.det(G[:,:2])),
                changed=gap(p+np.array([.08,.06])))


def compute():
    return dict(jet=jet(),pulse=[response(n,j) for n in grids for j in turns],
                disk=[disks(n,b) for n in grids for b in widths])


def audit(data):
    q=data['jet']
    require(abs(q['direct']-q['gap'])<1e-10 and abs(q['gap']-q['bound'])<1e-10
            and q['area']<q['bound']<q['changed'],'minimum')
    ratios=[]
    for j in turns:
        rows=[x for x in data['pulse'] if x['j']==j]
        x,y=rows[-1],rows[-2]
        require(max(abs(x[k]-x['a']/2) for k in ('front','back'))<1e-6,'front')
        require(abs(x['H']-j)<1e-6 and abs(x['degree']+1)<1e-6,'orientation')
        require(x['B']>.8 and abs(x['angle']-2*pi*j)<1e-6 and abs(x['a']-x['w'])<1e-6,'input')
        require(max(abs(x[k]-y[k]) for k in ('a','front','back','angle','degree','H','w'))<1e-6,'mesh')
        ratio=x['error']/max(1e-12,y['error'])
        require(abs(x['missing'])<1e-7 and x['K']*j>1e-4 and
                max(abs(x['K']/x['pred']-1),x['error'],x['merr'])<.001 and ratio<.4,'shift')
        ratios.append(ratio)
    require(abs(data['pulse'][-1]['pressure']-data['pulse'][-2]['pressure'])<1e-10,'sense')
    x,y=data['disk'][-2:]
    require(abs(x['C']/y['C']-4)<1e-6,'size')
    gap=0.
    for i,z in enumerate([x,y]):
        prev=data['disk'][i-4]
        require(z['B']>1e-6 and z['C']>1e-6 and abs(x['B']/y['B']-1)<1e-6,'cost')
        gap=max(gap,*(abs(z[k]/prev[k]-1) for k in ('B','C')))
        require(max(z['root'],abs(z['mean']))<1e-7 and gap<1e-5,'disk')
        ratio=z['err'][-1]/max(z['err'][-2],1e-12)
        require(z['err'][-1]<.01 and ratio<.4,'limit')
        ratios.append(ratio)
    return dict(ratios=ratios,change=gap)


def mutations(data):
    for key in ('front','orientation','shift','size','cost'):
        a=deepcopy(data)
        x=a['pulse'][-1]
        z=a['disk'][-1]
        if key=='front':
            x['front']=0.
        if key=='orientation':
            x['H']*=-1
        if key=='shift':
            x['K']=x['missing']
        if key=='size':
            z['C']=a['disk'][-2]['C']
        if key=='cost':
            z['B']=-z['B']
        yield a
