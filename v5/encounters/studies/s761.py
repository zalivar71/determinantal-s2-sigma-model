from pathlib import Path
import numpy as np
from itertools import combinations, product
import json

root=Path(__file__).resolve().parents[1]
def encode(z):
    return json.dumps(z,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'
eta=np.diag([-1.,1.,1.,1.])
def coefficient(g,vectors):
    # Four distinct tags, z_j^2=0. Only minors up to size two enter.
    K=np.array([np.r_[1.,-N[j]]*sg for j,sg in zip(g,[1,-1,1,-1])])
    pairs=list(combinations(range(4),2))
    M={}
    for i,j in pairs:
        M[i,j]=eta @ (np.outer(K[i],K[j])+np.outer(K[j],K[i]))*(vectors[i] @ vectors[j])
    d4=sq=0.
    for ij,A in M.items():
        B=M[tuple(k for k in range(4) if k not in ij)]
        for i,j in pairs:
            d4+=A[i,i]*B[j,j]-A[i,j]*B[j,i]
        sq+=np.trace(A)*np.trace(B)
    return -.5*d4+.125*sq

u,v=np.eye(2)
f=np.array([0.,0.,1.])
axes=np.array([[1.,0.,0.],[.5,np.sqrt(.75),0.],[-.5,np.sqrt(.75),0.]])
N=np.vstack([axes,-axes,-f,f])
def coeff(kind):
    b=np.array([np.cos(-np.pi/4+.02*(kind==2)), np.sin(-np.pi/4+.02*(kind==2))])
    plus=[u,v,u]
    minus=[v,u,v] if kind==1 else [u,v,v]
    return np.array([[coefficient((i,6,i+3,7),[a,b,c,h]) for h in (u,v)]
                     for i,(a,c) in enumerate(zip(plus,minus))])

def F(q):
    return np.exp(1-1/np.maximum(1.-q,1.e-6))
def winding(z):
    return float(np.angle(np.roll(z,-1)*z.conj()).sum()/(2*np.pi))

def D(X,rule,raw=False):
    x,y,z=X.T
    t,w=rule
    if raw:
        def direction(a):
            Y=X[:,None,:]+t[None,:,None]*a
            return F((Y*Y).sum(axis=-1))
        base=direction(2*f)*w
        return np.array([(base*direction(f-n)*direction(f+n)).sum(axis=1) for n in axes]).T
    r2=(x*x+y*y)[:,None]
    a=r2+(z[:,None]+t)**2+t*t
    base=F(r2+(z[:,None]+2*t)**2)*w
    vals=[]
    for n in axes:
        g=(2*(X @ n))[:,None]*t
        vals.append((base*F(a+g)*F(a-g)).sum(axis=1))
    return np.array(vals).T

def circle(n,r,z):
    t=2*np.pi*np.arange(n)/n
    return np.stack([r*np.cos(t),r*np.sin(t),np.full(n,z)],axis=1)
def volume(n,band):
    r,w=np.polynomial.legendre.leggauss(n)
    rule=np.polynomial.legendre.leggauss(3*n)
    lo,hi,b=(.25,.5,.25) if band else (0.,1.,np.sqrt(2.))
    R=(r+1)*(hi-lo)/2+lo
    angle=np.pi*np.arange(2*n)/(2*n)
    W=(hi-lo)/2*w*R
    A=B=diff=direct=0.
    m=coeff(0)
    for z,k in zip(b*(1+r)/2,b*w):
        X=np.array([np.outer(R,np.cos(angle)).ravel(),np.outer(R,np.sin(angle)).ravel(),np.full(2*n*n,z)]).T
        Y=D(X,rule)
        def integrate(vals):
            return 2*np.pi*k*(W @ vals.reshape(n,2*n).mean(axis=1))
        A+=integrate(Y[:,0]**2)
        B+=integrate(Y[:,0]*Y[:,1])
        diff+=integrate((Y[:,0]-Y[:,1])**2)/2
        direct+=integrate(((Y @ m)**2).sum(axis=1))
    return dict(A=A,B=B,diff=diff,work=direct/128,control=16*(3*A+6*B)/128)

gauss=np.polynomial.legendre.leggauss
def price():
    cf=volume(24,False)['work']
    q,w=gauss(96)
    def mass(j,k):
        r=k+(1+q)/2
        a=np.exp(-1/(k+1-r))
        c=a/(a+np.exp(-1/(r-k)))
        return 2*(j-1)*np.pi*(k**j/j+.5*w @ (c*c*r**(j-1)))
    r=(1+q)/2
    bulb=lambda p: 2*np.pi*w @ (r*r*F(r*r)**p)/64
    mh=mass(3,4)+12*bulb(1)+14*bulb(2)
    g=F(q*q)
    mb=mass(2,2)*(w @ (g*g))/8
    me=mass(3,2)
    a2=cf/(2*(mb+me))
    b=a2*(w @ g)/1024
    floor=3*np.exp(-27/7)/256*(5/16)**2*np.cos(np.pi/3+2*np.arcsin(1/6))
    return dict(cf=cf,a=np.sqrt(a2),mb=mb,me=me,b=b,reader=.5*a2*(mb+me),
                tag=4.5*b*b*1.25*mh,floor=floor,noise=3*floor*b*b/128)

def sample(P,H,ang,case,floor):
    gamma=.5
    strength=1.
    if case=='rotation':
        P=P @ np.array([[.6,.8],[-.8,.6]])
        strength=.67
    if case=='mirror':
        P=P*[1.,-1.]
    if case=='tagflip':
        gamma=-.5
    if case=='flat':
        gamma=0.
    L=-strength*(P @ H.T)*np.exp(1j*.34)
    if case in ('noF','noB','noE'):
        L*=0
    B=np.array([1.,1j*gamma])*np.exp(1j*.79)
    if case=='noH':
        B*=0
    phase=1.1+23*np.sin(ang+.3)+5*np.cos(2*ang)
    steps=np.arange(16)*np.pi/8
    t=phase[:,None]+steps
    d=(1j*np.exp(1j*t)[:,:,None]*L[:,None,:]+3j*np.exp(3j*t)[:,:,None]*B).real
    work=(d*d).sum(axis=-1)
    mirror_d=(1j*np.exp(1j*t)[:,:,None]*(L*[1.,-1.])[:,None,:]+3j*np.exp(3j*t)[:,:,None]*B).real
    contrast=np.max(abs(work-(mirror_d**2).sum(axis=-1)))
    if case=='noise':
        work+=3*floor/128*np.cos(4*t+ang[:,None]*11)
    def get(k):
        return work @ np.exp(-1j*k*steps)/16
    c4,c6=get(4),get(6)
    err=max(max(abs(c4+1.5*(L @ B)*np.exp(4j*phase))),max(abs(c6+2.25*(B @ B)*np.exp(6j*phase))))
    good=min(min(abs(c4)),min(abs(c6)))>1e-10
    cross=bool(gamma==0 and np.min(L[:,0].real)<0<np.max(L[:,0].real))
    good=good and not cross
    z=(c4**3*c6.conj()**2) if good else None
    return dict(name=case,contrast=contrast,cross=cross,low=min(abs(c4)),high=max(abs(c4)),clock=min(abs(c6)),error=err,
                winding=winding(z) if good else None,
                step=max(abs(np.angle(np.roll(z,-1)*z.conj()))) if good else None)

def compute():
    H=np.array([[coefficient((7,3,6,0),[a,u,u,b]) for a in (u,v)] for b in (u,v)])
    cost=price()
    rows=[]
    for n in (12,18,24):
        ang=np.arange(8*n)*np.pi/(4*n)
        ring=circle(8*n,3/8,0.)
        x,w=gauss(n)
        weights=w*F(x*x)
        rule=gauss(4*n)
        J=np.array([D(ring+np.array([q,0.,-q])/16,rule) for q in x])
        average=np.einsum('i,ijk->jk',weights,J)/weights.sum()
        raw=np.array([D(ring[::7]+np.array([q,0.,-q])/16,rule,True) for q in x])
        direct=np.max(abs(raw-J[:,::7]))
        output=[]
        for case in ['main','mirror','rotation','tagflip','noise','swap','drop0','drop1','drop2','noF','noB','noE','noH','flat']:
            M=coeff(int(case=='swap'))
            if case.startswith('drop'):
                M[int(case[-1])]=0.
            output.append(sample(average @ M,H,ang,case,cost['floor']))
        rows.append(dict(n=n,direct=direct,minimum=np.linalg.norm(average @ coeff(0),axis=1).min(),records=output))
    return dict(cost=cost,H=H.tolist(),grid=rows)
