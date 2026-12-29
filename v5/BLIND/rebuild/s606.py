from copy import deepcopy
from functools import lru_cache
from math import pi, sqrt, cos, fsum
import numpy as np


def need(x,key):
    if not x:
        raise ValueError(key)


@lru_cache(None)
def gauss(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return (x+1)/2,w/2


def jet(name):
    G=np.array([[.8,.2,-.3],[-.2,.7,.1]])
    if name=='one':
        G[:,1:]=0
    if name=='flat':
        G[:]=0
    K=np.array([cos(.4),0.])
    P=np.array([.9,-.6])
    M=np.eye(2)+G @ G.T
    d=np.linalg.det(M)
    inv=np.linalg.inv(M)
    beta=.6
    if name=='aligned':
        V=.5*K
        P=sqrt(d/(1-V@inv@V))*inv@V
        beta=K@inv@V
    H=sqrt(d+P@M@P)
    V=M@P/H
    L=(d*inv+np.outer(P,P))/H
    q=K@P
    A=G[:,0]
    S=-A@P
    j=-A@L@K
    deriv=((beta*H-q)*A+S*K-j*V)/H
    def read(p):
        vel=M@p/sqrt(d+p@M@p)
        gram=M-np.outer(vel,vel)
        return -sqrt(np.linalg.det(gram))*(A @ np.linalg.solve(gram,K))+beta*(A@p)
    errors=[]
    for h in (.001,.0005,.00025):
        grad=np.array([(read(P+h*e)-read(P-h*e))/(2*h) for e in np.eye(2)])
        errors.append(np.linalg.norm(grad-deriv))
    root=np.linalg.cholesky(L).T
    k,l=root@K,root@V
    imag=(complex(*k).conjugate()*complex(*l)).imag
    rhs=(A@L@A)*((beta*H-q)**2+imag**2)
    lhs=H*H*deriv@L@deriv
    return dict(name=name,square=lhs,error=abs(rhs-lhs),first=errors[0],mid=errors[1],last=errors[2])


def disk(a,c,n):
    t,wt=gauss(n)
    angle=np.arange(2*n)*pi/n
    radius=c*t[:,None]
    q=a/sqrt(1-a*a)+radius*np.cos(angle)
    r=c+radius*np.sin(angle)
    form=-2*a*r/(1+q*q+r*r)**2
    return 2*pi*c*(wt@(radius[:,0]*form.mean(axis=1)))


def shell(a,k,sign,n):
    c=.65
    t,wt=gauss(n)
    b=sqrt(1-a*a)
    x=1/t-1/(1-t)
    z=np.exp(-np.abs(x))
    theta=2*pi*np.where(x>=0,z/(1+z),1/(1+z))
    rate=2*pi*z/(1+z)**2*(1/t**2+1/(1-t)**2)
    q=a/b+sign*c*np.sin(theta)
    r=c*(1-np.cos(theta))
    qt=sign*c*np.cos(theta)*rate
    rt=c*np.sin(theta)*rate
    H=np.sqrt(1+q*q+r*r)
    Ht=(q*qt+r*rt)/H
    aq=q/H-a
    ar=r/H
    dq=k*(qt*H-q*Ht)/H**2
    dr=k*(rt*H-r*Ht)/H**2
    def metric(x,y,u,v):
        return (x*u+y*v+(x*q+y*r)*(u*q+v*r))/H
    aa=metric(aq,ar,aq,ar)
    ad=metric(aq,ar,dq,dr)
    dd=metric(dq,dr,dq,dr)
    w=wt@(H-a*q-b)
    B0=wt@aa
    alpha=Ht/H**2-a*qt/H**2
    # B1 of the positive orientation, using time reversal if needed.
    B1=wt@((t if sign==1 else t-1)*alpha)
    circ=disk(a,c,48 if n==128 else 96)
    pred=B0+B1+(sign*k-1)*circ/2
    parts=[]
    for j in range(k):
        s=(j+t)/k
        u,v=aq+s*dq,ar+s*dr
        flux=wt@metric(aq,ar,u,v)
        mom=wt@(q*u+r*v)
        current=wt@metric(1,0,u,v)
        yy=wt@(s**(2/3)/3*q*q/H*ar**2)
        gg=wt@(aa+2*s*ad+3*s*s*dd)
        pp=wt@(-s*ad-3*s*s*dd)-yy
        parts.append([flux,mom,current,yy,gg,pp,(-1)**j*(wt@r)])
    f,p,jm,yy,gg,pp,transverse=[fsum(v)/k for v in zip(*parts)]
    cost=fsum((yy,gg,pp))
    return dict(a=a,k=k,sign=sign,n=n,w=w,W=w*4*pi/3,Q=wt@(q-a/b),R=transverse,
                flux=f,momentum=p,current=jm,yy=yy,gg=gg,pp=pp,cost=cost,ratio=f/w,
                pred=pred,circle=sign*(wt@alpha),disk=circ,price_error=abs(f-cost))


def compute():
    jets=[jet(name) for name in ('two','one','aligned','flat')]
    rows=[shell(a,k,sig,n) for n in (128,256) for a,k in ((.6,2),(.6,16),(.6,64),(0.,16)) for sig in (1,-1)]
    return dict(jets=jets,rows=rows)


def audit(d):
    jets,rows=d['jets'],d['rows']
    need(len(jets)==4 and len(rows)==16,'size')
    last=max(r['last'] for r in jets)
    need(last<1e-6 and 8*last<max(r['first'] for r in jets),'FD')
    need(max(r['error'] for r in jets)<1e-11,'identity')
    need(min(r['square'] for r in jets[:2])>0 and max(r['square'] for r in jets[2:])<1e-12,'rank')
    for r in rows:
        need(abs(r['circle']-r['disk'])<1e-9,'disk')
        need(max(abs(r['flux']-r[key]) for key in ('pred','cost'))<1e-7,'response')
        need(abs(r['momentum']-r['w'])<1e-9 and abs(r['momentum']-r['a']*r['current']-r['flux'])<1e-9,'currents')
        need(max(abs(r['Q']),abs(r['R']))<1e-9 and r['w']>0,'charges')
        if r['a']==0:
            need(abs(r['flux']-r['w'])<1e-9,'silence')
        if r['k']==64:
            need(r['flux']*r['sign']<0,'opposite')
    for a in (0.,.6):
        w=[r['w'] for r in rows if r['a']==a]
        need(max(w)-min(w)<1e-9,'same price')
    diff=max(abs(r[key]-s[key]) for r,s in zip(rows[:8],rows[8:]) for key in r if key!='n')
    need(diff<1e-7,'grid')
    return dict(grid=diff,jet=last,price=max(r['price_error'] for r in rows),
                disk=max(abs(r['circle']-r['disk']) for r in rows),
                order=max(abs(r['pred']-r['flux']) for r in rows))


def mutations(d):
    for key,i,field in (('jets',0,'error'),('jets',3,'square'),('rows',3,'momentum'),('rows',6,'disk'),('rows',4,'cost')):
        bad=deepcopy(d)
        bad[key][i][field]+=1
        yield bad
