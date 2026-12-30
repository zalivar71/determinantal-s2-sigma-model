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
def quartic():
    # Direct graph determinant, remove its second degree and extrapolate.
    X=np.array([.42,-.57,.82,.16])
    Y=np.array([.31,.53,.27,-.11])
    a,b=.77,.59
    def lag(h,c,sg):
        i=u
        j=np.array([c,np.sqrt(1-c*c)])*sg
        q=h*(a*i+b*j)
        d=h*(np.outer(X,i)+np.outer(Y,j))
        t=d @ q
        m=d @ d.T+np.outer(t,t)/(1-q @ q)
        return (1-np.sqrt(-np.linalg.det(eta+m))+.5*np.trace(eta @ (d @ d.T)))/h**4
    def diff(h):
        return sum((lag(h,1,s)-lag(h,0,s))/2 for s in (1,-1))
    xx,yy,xy=X @ eta @ X,Y @ eta @ Y,X @ eta @ Y
    target=.5*(xx*yy-a*a*yy-b*b*xx-2*a*b*xy)
    z=[diff(h) for h in (.08,.04,.02)]
    return dict(target=target,raw=z,estimate=(z[0]-20*z[1]+64*z[2])/45)

def profile(n):
    # RK4 for k''+k'/r=2k+rho and g''+g'/r=k.
    step=1/(16*n)
    def rhs(r,x):
        k,dk,g,dg=x
        return np.array([dk,2*k+F((16*r)**2)-dk/r,dg,k-dg/r])
    v=step
    x=np.array([v*v/4-255.5*v**4/16,v/2-255.5*v**3/4,v**4/64,v**3/16])
    data=[np.zeros(4),x]
    for i in range(1,41*n):
        r=i*step
        d=rhs(r,x)
        e=rhs(r+step/2,x+step*d/2)
        f=rhs(r+step/2,x+step*e/2)
        h=rhs(r+step,x+step*f)
        x=x+step*(d+2*e+2*f+h)/6
        data.append(x)
    data=np.array(data)
    # Independent integral identities at r=2 from the radial logarithmic kernel.
    a,b=gauss(96)
    s=np.r_[(a+1)/32,1/16+(a+1)*31/32]
    w=np.r_[b/32,b*31/32]*s*np.log(2/s)
    def get(x,i=2):
        return np.interp(x,np.arange(len(data))*step,data[:,i])
    error=max(abs(w @ (2*get(s,0)+F((16*s)**2))-get(2.,0)),abs(w @ get(s,0)-get(2.)))
    return get,error

def price(n,cf):
    get,error=profile(n)
    t,w=gauss(64)
    def ring(a,b):
        r=a+(t+1)*(b-a)/2
        return r,w*np.pi*(b-a)*r
    def cutoff(x):
        a=np.exp(-1/(1-x))
        return a/(a+np.exp(-1/x))
    def avg(r,k):
        ang=np.pi*(np.arange(128)+.5)/128
        d=np.sqrt(r[:,None]**2+.25-r[:,None]*np.cos(ang))
        return ((1+get(d))**k).mean(axis=1)
    r,m=ring(0,1.75)
    s,l=ring(1.75,2)
    cut=cutoff((t+1)/2)
    mg=m @ avg(r,1)+(l*cut**2) @ avg(s,1)
    p,v=ring(1.375,1.625)
    f=F(t*t)
    mf=w @ f**2
    mb=v @ (f*f)*(24+w @ cut**2)
    overlap=2*(3+3/np.sqrt(2))*((v*f) @ avg(p,.5))*(w @ f)
    mass=6*mg*mf+mb+overlap
    a2=cf/(18*mass)
    return dict(g=get(2.),error=error,mass=mass,bridge=mb,overlap=overlap,
                a2=a2,reader=4.5*a2*mass,cf=cf,c=a2*mf/4096)
def rot(t):
    return np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
def area(B):
    return np.linalg.det(B[1:]-B[0])
def sample(n):
    t,w=gauss(n)
    z,h=gauss(2*n)
    rule=gauss(4*n)
    radius=(1+t)/32
    ang=np.pi*np.arange(2*n)/n
    rr,aa=np.meshgrid(radius,ang)
    X=np.stack([rr*np.cos(aa)+.5*np.cos(np.pi/12),
                rr*np.sin(aa)+.5*np.sin(np.pi/12)],axis=-1).reshape(-1,2)
    weight=np.tile(w*radius*F((16*radius)**2)/32,n*2)*np.pi/n
    E=np.array([rot(i*2*np.pi/3)[:,0] for i in range(3)])
    M=coeff(0)
    T=np.linalg.solve(E[:2],M[:2]).T
    dirs=np.array([u,(u+v)/np.sqrt(2)])
    forms=[]; direct=[]
    for j in range(3):
        x=X @ rot(j*np.pi/3).T
        form=np.zeros((3,3))
        q0=np.zeros(2)
        for a,b in zip(z,h):
            Y=np.column_stack([x,np.full(len(x),(a+1)/np.sqrt(2))])
            A=D(Y,rule)
            wt=weight*b*np.sqrt(2)
            form+=A.T @ (wt[:,None]*A)
            B=A @ M
            q0+=wt @ (2*(B @ dirs.T)*(B @ (rot(np.pi/2) @ dirs.T)))
        forms.append(form)
        direct.append(q0)
    S=np.array([E.T @ k @ E for k in forms])
    sym=max(np.max(abs(o @ S[0] @ o.T-g)) for o,g in zip([rot(i*2*np.pi/3) for i in range(3)],S))
    anisotropy=E[0] @ S[0] @ E[0]-E[1] @ S[0] @ E[1]
    d=(S[0,0,0]-S[0,1,1])/2
    expected=-3*np.sqrt(3)*np.sum(T*T)*np.linalg.det(T)*(d*d+S[0,0,1]**2)
    def read(m):
        A=np.array([m.T @ k @ m for k in forms])
        return np.stack((2*A[:,0,1],A[:,1,1]-A[:,0,0]),axis=1)
    Q=read(M)
    R=max(np.linalg.norm(Q[1:]-Q[0],axis=1))
    margin=abs(expected)/(8*(R+1))
    rotated=read(M @ rot(.73).T)
    flipped=read(M*[1,-1])
    dropped=read(M*np.array([[1],[1],[0]]))
    uniform=np.tile(np.mean(Q,axis=0),(3,1))
    perturb=margin*np.array([[1,0],[0,-1],[-.6,.8]])
    cases=dict(main=Q,mirror=flipped,rotate=rotated,swap=read(coeff(1)),drop2=dropped,
               common=-Q,reverse=Q[::-1],equalweights=uniform,noSource=Q*0,noise=Q+perturb)
    return dict(n=n,expected=expected,anisotropy=anisotropy,sym=sym,
                agreement=np.max(abs(Q-direct)),M=M.tolist(),margin=margin,
                cases={k:dict(b=q.tolist(),area=area(q)) for k,q in cases.items()})
def compute():
    cf=volume(24,False)['work']
    return dict(vertex=quartic(),cost=[price(n,cf) for n in (32,64,128)],
                grid=[sample(n) for n in (8,12,18,24)])
