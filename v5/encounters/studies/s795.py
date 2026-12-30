"""Finite checks for 795. Analytic smooth continuation is separate."""
from pathlib import Path
import numpy as np
import json

p=Path(__file__).resolve().parents[1]
pi=np.pi
R0=.75
E=np.eye(3)
B=np.diag([1.,-1.,-1.])

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def quotient(x,n):
    x,y,z=x.T
    a=(x+1j*y)**n
    return np.column_stack((a.real,z*a.imag,z*z-2*(x*x+y*y)))

def map_value(Y):
    r=np.linalg.norm(Y,axis=1)
    d=Y/np.where(r>0,r,1)[:,None]
    t=r/R0
    f=pi*np.maximum(1-t,0.)
    pick=(t>.75)&(t<1)
    h=4*t[pick]-3
    # smooth positive taper
    f[pick]*=1/(1+np.exp(np.clip(-1/h+1/(1-h),-700,700)))
    c=np.cos(2*f)[:,None]
    return c*E[0]+np.sin(2*f)[:,None]*np.cross(d,E[0])+(1-c)*d*d[:,0,None]

def group(n):
    gs=[]
    chars=[]
    old=[]
    for j in range(2*n):
        t=pi*j/n
        c,s=np.cos(t),np.sin(t)
        R=np.array([[c,-s,0],[s,c,0],[0,0,1]])
        for i,b in enumerate((E,B)):
            gs.append(R @ b)
            chars.append((-1)**j)
            if j%2==0:
                old.append((-1)**i*R @ b)
    g=np.array(gs)
    ch=np.array(chars)
    x=np.array([.32,.19,.27])
    Y=quotient(g @ x,n)
    N=map_value(Y)
    Q=np.array([.29,-.45,.81])
    q=np.column_stack((ch,ch,np.ones_like(ch)))*Q
    t=np.linspace(-R0,R0,401)
    pos=t>=0
    y=np.zeros((len(t),3))
    y[pos,2]=np.sqrt(t[pos])
    y[~pos]=np.sqrt(-t[~pos,None]/2)*np.array([np.cos(pi/(2*n)),np.sin(pi/(2*n)),0])
    c=map_value(quotient(y,n))
    arg=np.unwrap(np.angle(c[:,0]+1j*c[:,1]))
    err=max(np.max(abs(Y-Y[0]*np.column_stack((ch,ch,np.ones_like(ch))))),
            np.max(abs(N-N[0]*np.column_stack((np.ones_like(ch),np.ones_like(ch),ch)))),
            np.max(abs(q.mean(axis=0)-[0,0,Q[2]])),np.max(abs(c[:,2])),
            np.max(abs(g.mean(axis=0))),np.max(abs((g*ch[:,None,None]).mean(axis=0))))
    return dict(n=n,order=len(gs),kernel=int(sum(ch>0)),old=np.mean(old,axis=0).tolist(),
                winding=float((arg[-1]-arg[0])/(2*pi)),err=float(err))

def lift(n,s,half,m):
    t=(np.arange(m*n+1)+.31)*2*pi/m
    u=np.cos(t)/np.sqrt(2)
    d=np.column_stack((u,np.sin(t),s*u))
    # cos and sin times the same positive denominator
    angle=np.mod(np.arctan2(-s*np.sin(t),-u*u),2*pi)
    rad=R0*(1-angle/(2*pi))
    Y=d*rad[:,None]
    a,v,w=Y.T
    lo=np.maximum(abs(a)**(2/n),-w/2)
    hi=np.full_like(lo,2.)
    for _ in range(60):
        q=(lo+hi)/2
        ok=(q**n-a*a)*(w+2*q)<v*v
        lo=np.where(ok,q,lo)
        hi=np.where(ok,hi,q)
    q=(lo+hi)/2
    z=half*np.sqrt(w+2*q)
    y=v/z
    ang=np.unwrap(np.angle(a+1j*y))
    xy=np.sqrt(q)*np.exp(1j*ang/n)
    X=np.column_stack((xy.real,xy.imag,z))
    Y2=quotient(X,n)
    err=max(np.max(abs(Y2-Y)),np.max(abs(map_value(Y2)-s*E[2])),
            np.linalg.norm(X[0]-X[-1]),abs((ang[-1]-ang[0])/(2*pi)-half*n))
    jac=n*n*q**(n-1)*(2*z*z+4/n*y*y*q**(1-n))
    return X[:-1],float(err),float(min(jac)),float(min(abs(z)))

def cross2(x,y):
    return x[...,0]*y[...,1]-x[...,1]*y[...,0]

def link(A,B,view):
    w=np.array(view,dtype=float)
    w/=np.linalg.norm(w)
    u=np.cross(w,E[0])
    u/=np.linalg.norm(u)
    axes=np.stack((u,np.cross(w,u),w))
    a=A @ axes.T
    b=B @ axes.T
    da=np.roll(a,-1,axis=0)-a
    db=np.roll(b,-1,axis=0)-b
    signs=[]
    gap=1.
    for j in range(0,len(a),48):
        h=a[j:j+48,None,:]
        d=da[j:j+48,None,:]
        # Check all overlapping projected edge boxes, endpoints included
        eps=1.e-12
        select=np.all((np.minimum(h,h+d)<=np.maximum(b,b+db)+eps)[...,:2]&
                      (np.minimum(b,b+db)<=np.maximum(h,h+d)+eps)[...,:2],axis=2)
        i,k=np.where(select)
        if not len(i):
            continue
        x=h[i,0]
        dx=d[i,0]
        r=b[k]-x
        dy=db[k]
        det=cross2(dx,dy)
        scale=np.linalg.norm(dx[:,:2],axis=1)*np.linalg.norm(dy[:,:2],axis=1)
        if np.any(abs(det)<=eps*scale):
            raise ValueError('parallel boxes')
        s=cross2(r,dy)/det
        t=cross2(r,dx)/det
        use=np.minimum.reduce([s,1-s,t,1-t])>=-eps
        if not np.any(use):
            continue
        dz=s*dx[:,2]-t*dy[:,2]-r[:,2]
        gap=min(gap,float(min(np.minimum.reduce([s,1-s,t,1-t,abs(dz),abs(det)/scale])[use])))
        if gap<=1.e-9:
            raise ValueError('projection')
        signs.extend(np.sign(det[use]*dz[use]).tolist())
    return abs(sum(signs)/2),gap,len(signs)

def fibres(n,m):
    curves={}
    err=0.
    jac=height=10.
    for s in (1,-1):
        for half in (1,-1):
            X,g,j,h=lift(n,s,half,m)
            curves[s,half]=X
            err=max(err,g)
            jac=min(jac,j)
            height=min(height,h)
    tests=[]
    for view in ([.371,-.826,1.],[1.,.497,.293]):
        vals=[link(curves[1,i],curves[-1,j],view) for i in (1,-1) for j in (1,-1)]
        tests.append(dict(view=view,abs_link=[x[0] for x in vals],margin=min(x[1] for x in vals),
                          crossings=[x[2] for x in vals]))
    return dict(n=n,steps=m,err=err,jac=jac,height=height,tests=tests)

def early(m,delta,lam):
    nodes,wt=np.polynomial.legendre.leggauss(m)
    rho=(1+nodes[:,None])/2
    z=rho*nodes[None,:]
    vol=pi*rho*rho*wt[:,None]*wt[None,:]
    t=rho**2
    u=1/(1-t)
    f=np.exp(-u)
    f1=-f*u**2
    f2=f*(u**4-2*u**3)
    f3=f*(-u**6+6*u**5-6*u**4)
    psi=3*f+2*t*f1
    psi1=5*f1+2*t*f2
    psi2=7*f2+2*t*f3
    dz=2*z*psi1
    dzz=2*psi1+4*z*z*psi2
    s=1/np.sqrt(3)+delta*psi
    r=lam*dz
    h2=1+s*s+r*r
    I=-np.sum(vol*r*(s*delta*dz+r*lam*dzz)/h2)
    J=np.sum(vol*lam*dzz*np.log(h2)/2)
    return dict(m=m,delta=delta,lam=lam,direct=float(I),parts=float(J),
                dipole=float(-np.sum(vol*z*r)),mean=float(np.sum(vol*psi)),low=float(min(s[:,0])))

def compute():
    return dict(groups=[group(n) for n in (2,3)],
                fibres=[fibres(n,m) for n in (2,3) for m in (128,256)],
                early=[early(m,d,l) for m in (96,192) for d,l in ((.1,0),(.1,.01),(.1,-.01),(0,.01))])
