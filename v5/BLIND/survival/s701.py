from pathlib import Path
import math
import json
import numpy as np


def encode(data):
    return json.dumps(data,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n'


def bump(u):
    v=np.zeros_like(u)
    m=np.abs(u)<1
    v[m]=np.exp(1-1/(1-u[m]**2))
    return v


def line(n):
    z=np.arange(-n,n+1,dtype=float)/n
    x=.9*z*bump(z)
    y=.6*z*bump(z)
    p,q=x*x,y*y
    order=(2*p.sum()/n)*(2*q.sum()/n)
    prod=np.outer(x,y)
    jac=(1-prod**2)/2
    checks=[]
    for sign in (-1,1):
        d=(1-sign*prod)**2/(1-prod**2)
        B=(1-d)**2/d
        checks.append(float(np.sum(jac*B)/n**2))
    return dict(n=n,order=order,costs=checks)


def jets():
    rng=np.random.default_rng(701)
    residual=[]
    for scale in (.02,.5,2.,5.):
        for _ in range(32):
            G=rng.normal(size=(2,3))*scale
            pi=rng.normal(size=2)*scale
            axis=rng.normal(size=3)
            axis/=np.linalg.norm(axis)
            S=-G.T @ pi
            M=np.eye(2)+G @ G.T
            H=math.sqrt(np.linalg.det(M)+pi @ M @ pi)
            V=M @ pi/H
            C=M-np.outer(V,V)
            d=math.sqrt(np.linalg.det(C))
            La=d*np.linalg.inv(C)
            e=V @ La @ V+d-1
            g=G @ axis
            t=1-d+g @ La @ g
            s=S @ axis
            area=V[0]*g[1]-V[1]*g[0]
            B=((1-d)**2+area**2)/d
            Dp=np.linalg.det(M-np.outer(g,g))-1
            residual.append([e*t-s*s-(e-t-Dp),e-t-B-Dp/d,
                             e*t-s*s-B+(1-1/d)*Dp,max(0,B-3*e**2),np.linalg.norm(La @ V-pi),
                             d*B-e*e+s*s+(H-d)*(e-t),max(0,max(1,d)*B-e*e+s*s)])
    return np.max(abs(np.array(residual)),axis=0).tolist()


def chi(r):
    return 8*(r-2)*bump(r-2)/r**2


def dot(a,b):
    return np.sum(a*b,axis=1)


def radial(dx,kind):
    dt=dx/4
    steps=round(.1/dt)
    r=dx*np.arange(1,round(4/dx)+1)
    ell=9.
    vol=4*math.pi*r*r*dx
    def grad(q):
        g=np.zeros_like(q)
        g[2:-2]=(8*(q[3:-1]-q[1:-3])-(q[4:]-q[:-4]))/(12*dx)
        return g
    def col(x):
        return x[:,None]
    def field(U):
        N,pi=U
        g=grad(N)
        s=-dot(g,pi)
        g2=dot(g,g)
        Z=g2+dot(pi,pi)+s*s
        H=np.sqrt(1+Z)
        e=Z/(1+H)
        V=(pi-col(s)*g)/col(H)
        B=(g-col(s)*pi)/col(H)
        d1=(g2-e)/H
        return g,s,H,e,V,B,d1
    def rhs(U):
        N,pi=U
        g,s,H,e,V,B,d1=field(U)
        source=grad(B)+2*B/col(r)+col(dot(g,B)-dot(pi,V))*N
        return np.stack((V,source))
    def obs(U):
        N,pi=U
        g,s,H,e,V,B,d1=field(U)
        d=d1+1
        ar=dot(N,np.cross(V,g))
        W=e @ vol
        moment=(r*s)@vol/3
        I=W*W/2-W*moment/ell
        stress=(-d1+dot(g,B)/3)@vol
        norm=np.max(abs(dot(N,N)-1))
        orth=np.max(abs(dot(N,pi)))
        arnorm=(np.abs(ar)/np.sqrt(d))@vol/2
        Bbar=(d1**2+ar**2/3)/d
        coef=(2/3)*d1*dot(g,g)/d
        def over(x):
            return np.divide(x,e,out=np.zeros_like(x),where=e>0)@vol
        terms=[over(Bbar),over(s*s/3),over(np.maximum(-coef,0)),over(np.maximum(coef,0))]
        return dict(W=W,I=I,stress=stress,terms=terms,area=arnorm,
                    dcenter=d[round(2/dx)-1],norm=norm,orth=orth,
                    edge=float(max(e[r>3.5])),tensor=np.stack((e,s,-d1,dot(g,B))))
    f=chi(r)
    N=np.zeros((len(r),3))
    N[:,0]=1.
    pi=np.zeros_like(N)
    kap=1. if kind=='curved' else 0.
    if kind=='kinetic':
        pi[:,1]=f
    else:
        z,w=np.polynomial.legendre.leggauss(8)
        parts=dx/2*chi(col(r)+dx*(z+1)/2)@w
        angle=-np.cumsum(parts[::-1])[::-1]*math.sqrt(1+kap**2)
        axis=np.array([kap,0.,1.])/math.sqrt(1+kap**2)
        N=N*col(np.cos(angle))+np.cross(axis,N)*col(np.sin(angle))+col(1-np.cos(angle))*axis*axis[0]
    U=np.stack((N,pi))
    old=obs(U)
    tensor=old.pop('tensor')
    g,s,H,e,V,B,d1=field(U)
    darea=dot(N,np.cross(rhs(U)[1]/col(H),g))
    target=-kap*f**3/(1+f*f)
    err=np.max(abs(darea-target))
    predicted=(abs(target)/(1+f*f)**.25)@vol/2
    Q=np.linalg.norm(vol @ np.cross(N,pi))
    readings=[]
    for j in range(steps+1):
        q=obs(U)
        q.pop('tensor')
        readings.append(q)
        if j==steps:
            break
        k1=rhs(U)
        k2=rhs(U+.5*dt*k1)
        k3=rhs(U+.5*dt*k2)
        k4=rhs(U+dt*k3)
        U+=dt/6*(k1+2*k2+2*k3+k4)
    coeff=np.ones(steps+1)
    coeff[1:-1:2]=4
    coeff[2:-1:2]=2
    J=coeff*dt/3
    total=J @ np.array([q['terms'] for q in readings])
    delta=-ell*(readings[-1]['I']-old['I'])/old['W']
    return dict(kind=kind,dx=dx,Q=Q,initial=old,half=readings[steps//2],final=readings[-1],
                drift=max(abs(q['W']-old['W']) for q in readings),area_prime=predicted,
                derivative_error=err,delta=delta,terms=total.tolist(),
                stress=J @ np.array([q['stress'] for q in readings]),
                constraint=max(max(q['norm'],q['orth'],q['edge']) for q in readings)),tensor


def compute():
    rows=[]
    init=[]
    for dx in (.01,.005):
        d=[]
        for kind in ('kinetic','straight','curved'):
            row,tensor=radial(dx,kind)
            rows.append(row)
            d.append(tensor)
        init.append([float(np.max(abs(d[1]-d[2]))),float(np.max(abs(d[0][0]-d[2][0])))])
    return dict(line=[line(n) for n in (120,240)],jets=jets(),rows=rows,initial_errors=init)
