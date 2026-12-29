from functools import lru_cache
from copy import deepcopy
from math import sqrt, pi, sin, cos
import numpy as np


def need(x,key):
    if not x:
        raise ValueError(key)


@lru_cache(None)
def rule(n):
    return np.polynomial.legendre.leggauss(n)


def dot(a,b):
    return (a*b).sum(axis=-1)


def ball(n,ell,ratio):
    A=np.array([1.,2.,4.])
    d=np.array([.3,-.5,.8])
    C=np.array([[0.,.6,-.4],[.6,0.,.7],[-.4,.7,0.]])
    lam=.01
    u,w=rule(n)
    r,mu,t=[a.ravel() for a in np.meshgrid(ratio*(u+1)/2,u,np.arange(2*n)*pi/n,indexing='ij')]
    wt=3/(8*n*ratio**2)*r*r*np.repeat(np.outer(w,w).ravel(),2*n)
    radial=r*np.sqrt(1-mu**2)
    y=np.column_stack([radial*np.cos(t),radial*np.sin(t),r*mu])
    U=ell*sqrt(lam)*dot(y,A*y)/2
    V=ell*sqrt(lam)*dot(y,y@C)/2
    s=np.sqrt(1-V*V)
    N=np.column_stack([s*np.cos(U),s*np.sin(U),V])
    Nu=np.column_stack([-N[:,1],N[:,0],np.zeros_like(U)])
    Nv=np.column_stack([-V/s*np.cos(U),-V/s*np.sin(U),np.ones_like(U)])
    vel=-sqrt(lam)*(y@d)[:,None]*Nv
    G=sqrt(lam)*(Nu[:,:,None]*(A*y)[:,None,:]+Nv[:,:,None]*(y@C)[:,None,:])
    g=G.transpose(0,2,1)
    E=dot(N[:,None,:],np.cross(vel[:,None,:],g))
    B=dot(N[:,None,:],np.cross(g[:,[1,2,0]],g[:,[2,0,1]]))
    M=np.eye(3)+G@g
    Dmat=M-vel[:,:,None]*vel[:,None,:]
    D=np.linalg.det(Dmat)
    Pi=np.sqrt(D)[:,None]*np.linalg.solve(Dmat,vel[:,:,None])[:,:,0]
    H=np.sqrt(D)+dot(vel,Pi)
    reverse=(M@Pi[:,:,None])[:,:,0]/H[:,None]
    F=np.column_stack([E,B])/lam
    avg=wt@F
    L=np.diag(np.r_[A,np.roll(A,-1)-np.roll(A,-2)])/5
    pred=ratio**2*L @ np.r_[d,.7,-.4,.6]
    pf=avg[:3]@avg[3:]
    length=wt @ np.linalg.norm(F,axis=1)
    scaled=4*pi*ratio**3/3*(wt@(H-1))/lam
    return dict(n=n,ell=ell,ratio=ratio,avg=avg.tolist(),pf=pf,rank=int(np.linalg.matrix_rank(L)),
                error=max(abs(avg-pred)),Dmin=D.min(),inverse=abs(reverse-vel).max(),
                zero=max(abs(dot(E,B))),margin=length**2-avg@avg-2*abs(pf),
                loss=length-np.linalg.norm(avg),scaled=scaled,cost=scaled*lam*ell**3)


def trace(j,n):
    p,q,c,d=.2,.3,.4,.25
    t=np.arange(n)*2*pi/(n*j)
    co=np.cos(j*t)
    si=np.sin(j*t)
    def mean(s):
        return np.array([0.,q*d*cos(j*s)*co.mean(),c*d*cos(j*s)*(co*co).mean(),
                         q*d*sin(j*s)*si.mean(),-p*c*co.mean(),p*q])
    y=mean(0.)
    full=np.mean([mean(s) for s in t],axis=0)
    x,w=rule(12 if n==32 else 24)
    gamma=pi/3
    err=0.
    tests=[]
    for phase in (0.,.7,1.3,2.1):
        m=(w/2)@np.array([mean((phase+gamma*h)/j) for h in x])
        pred=np.array([0.,0.,c*d*cos(phase)*sin(gamma)/(2*gamma),0.,0.,p*q])
        err=max(err,max(abs(m-pred)))
        tests.append(2*abs(m[:3]@m[3:])/np.linalg.norm(m))
    return dict(j=j,n=n,instant=y[:3]@y[3:],period=full[:3]@full[3:],error=err,
                diag=np.mean(tests),tests=tests)


def disk(n,e):
    x,w=rule(n)
    r=(1+x)/2
    z=1/r-1/(1-r)
    h=np.exp(-np.abs(z))
    t=np.where(z>=0,h/(1+h),1/(1+h))
    f=pi*(1-t)
    a=pi*h/(1+h)**2*(1/r**2+1/(1-r)**2)/e
    b=np.sin(f)/(r*e)
    area=a*b
    work=np.sqrt((1+a*a)*(1+b*b))-1
    wt=pi*r*w*e*e
    return dict(n=n,e=e,area=wt@area,square=wt@(area**2),scaled=e*e*(wt@(area**2)),
                work=wt@work,gap=wt@work-4*pi)


def compute():
    return dict(balls=[ball(n,e,h) for n in (8,16) for e,h in [(1.,1.),(.5,1.),(.25,1.),(1.,.5),(1.,.25)]],
                traces=[trace(j,n) for n in (32,64) for j in (4,16,64)],
                disks=[disk(n,2.**(-k)) for n in (128,256) for k in range(1,6)])


def audit(d):
    balls,traces,disks=(d[k] for k in ('balls','traces','disks'))
    need((len(balls),len(traces),len(disks))==(10,6,10),'counts')
    for s in balls:
        need(s['Dmin']>0 and s['rank']==6,'jets')
        need(max(s['error'],s['zero'],s['inverse'])<1e-11,'area')
        need(s['margin']>=-1e-11 and s['loss']>0,'unresolved')
        if s['ratio']==1:
            need(abs(s['pf'])>.001,'rank')
        need(abs(s['pf']/balls[0]['pf']-s['ratio']**4)<1e-10,'window')
    grid=max(abs(x['scaled']-y['scaled']) for x,y in zip(balls[:5],balls[5:]))
    need(grid<1e-8,'grid')
    for s in traces:
        need(abs(s['instant']-.2*.3*.4*.25/2)<1e-12 and abs(s['period'])<1e-12,'slice')
        need(s['error']<1e-11 and s['diag']>.001,'diagonal')
    for s in disks:
        need(abs(s['area']-4*pi)<1e-9 and abs(s['scaled']/disks[0]['scaled']-1)<1e-9,'degree')
        need(s['gap']>=-1e-10,'cost')
    for i in (0,5):
        need(all(disks[j]['gap']>disks[j+1]['gap'] for j in range(i,i+4)),'ordering')
    difference=max(abs(x['work']-y['work']) for x,y in zip(disks[:5],disks[5:]))
    need(difference<1e-6,'work grid')
    return dict(grid=grid,disk=difference,inverse=max(s['inverse'] for s in balls),
                zero=max(s['zero'] for s in balls))


def mutations(d):
    for group,i,key in [('balls',1,'error'),('balls',4,'pf'),('traces',0,'instant'),
                        ('traces',4,'period'),('disks',2,'scaled'),('disks',4,'work')]:
        bad=deepcopy(d)
        bad[group][i][key]+=1
        yield bad
