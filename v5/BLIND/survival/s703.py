from pathlib import Path
import math
import json
import numpy as np


def encode(data):
    return json.dumps(data,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n'


def jets():
    rng=np.random.default_rng(703)
    err=[]
    for j in range(96):
        frame=np.linalg.qr(rng.normal(size=(3,3)))[0]
        u,b=frame[:,0],frame[:,1]
        l=rng.uniform(.1,2)
        H=math.sqrt(2+l*l)
        def T(a):
            G=np.outer(a,[1.,0.])
            V=np.array([0.,math.sqrt(1-(1+a @ a)/H**2)])
            J=np.vstack([V,G])
            eta=np.diag([-1.,1.,1.,1.])
            m=eta+J @ J.T
            return (eta-math.sqrt(-np.linalg.det(m))*np.linalg.inv(m))[1:,1:]
        h=1e-4
        grad=(T((l+h)*u)-T((l-h)*u))/(2*h)
        target=-2*l/H*(np.eye(3)-np.outer(u,u))
        err.append([np.max(abs(grad-target)),max(0,np.linalg.eigvalsh(grad)[-1])])
    fake=np.linalg.eigvalsh((T(l*u+h*b)-T(l*u-h*b))/(2*h))
    speed=.6
    D=1-speed**2
    return dict(errors=np.max(err,axis=0).tolist(),rotated=fake.tolist(),
                uniform=[speed**2/math.sqrt(D),1-math.sqrt(D)])


def bump(r):
    f=np.zeros_like(r)
    mask=abs(r-2)<1
    f[mask]=np.exp(1-1/(1-(r[mask]-2)**2))
    return f


def dot(x,y):
    return np.einsum('ij,ij->j',x,y)


def radial(lam,m):
    dx=1/(lam*m)
    r=np.arange(1,4*lam*m+1)*dx
    vol=4*math.pi*r*r*dx
    a=bump(r)
    da=np.zeros_like(a)
    mask=a>0
    da[mask]=-2*(r[mask]-2)*a[mask]/(1-(r[mask]-2)**2)**2
    # Integrated phase from 0, fourth order midpoint/endpoint rule on each cell.
    mid=bump(r-dx/2)
    H0=1/np.sqrt(1-(.35*a)**2)
    target=vol@(H0-1)
    limit=vol@(H0*(.35*a)**2)/2
    def initial(b):
        A=b*a
        H=1/np.sqrt(1-A*A)
        theta=lam*dx/6*np.cumsum(H+np.roll(H,1)+4/np.sqrt(1-(b*mid)**2))
        w=A*np.sin(theta)
        z=w/lam
        g=b*da*np.sin(theta)/lam+A*H*np.cos(theta)
        height=np.sqrt(1-z*z)
        Htrue=np.sqrt((1+(g/height)**2)/(1-w*w))
        N=np.array([z,0*z,height])
        G=np.array([g,0*g,-g*z/height])
        pi=np.array([0*z,Htrue*w,0*z])
        return (Htrue-1)@vol-target,np.stack((N,G,pi)),w
    lo,hi=.3,.4
    if not initial(lo)[0]<0<initial(hi)[0]:
        raise ArithmeticError('price bracket')
    for _ in range(44):
        b=(hi+lo)/2
        if initial(b)[0]>0:
            hi=b
        else:
            lo=b
    residual,U,w=initial(b)
    def grad(y):
        g=np.zeros_like(y)
        g[:,2:-2]=(8*(y[:,3:-1]-y[:,1:-3])-(y[:,4:]-y[:,:-4]))/(12*dx)
        return g
    def field(U):
        N,G,P=U
        s=-dot(G,P)
        H=np.sqrt(1+dot(G,G)+dot(P,P)+s*s)
        return s,H,(P-G*s)/H,(G-P*s)/H
    def rhs(U):
        N,G,P=U
        s,H,V,Y=field(U)
        return np.stack((V,grad(V),grad(Y)+Y*(2/r)+N*(dot(G,Y)-dot(P,V))))
    M=4*math.pi
    steps=2*math.ceil(2*M*m)
    dt=M/(lam*steps)
    sample=abs(w)>=.2
    old=w[sample]+0j
    angle=np.zeros_like(old.real)
    values=[]
    for j in range(steps+1):
        if j%4==0 or j==steps:
            t=dt*j
            N,G,P=U
            s,H,V,Y=field(U)
            Z=N[0]+1j*N[1]
            current=Z[sample]*lam
            angle+=np.angle(current*old.conj())
            old=current
            k=dot(P,V)
            err=np.max(abs(lam*Z-w*np.exp(1j*lam*t)))
            defect=max(np.max(abs(dot(N,N)-1)),np.max(abs(dot(N,P))),np.max(abs(dot(N,G))))
            values.append([t,(H-1)@vol,k @ vol,abs(s)@vol,max(abs(Z)),abs((V[0]+1j*V[1])@vol),
                           err,defect,max(H[r>3.9]-1),min(abs(current)),min((1+dot(G,G))/H)])
        if j==steps:
            break
        k1=rhs(U)
        k2=rhs(U+dt/2*k1)
        k3=rhs(U+dt/2*k2)
        k4=rhs(U+dt*k3)
        U+=dt/6*(k1+2*k2+2*k3+k4)
    t,E,K,L,Z,linear,err,defect,edge,amin,dmin=np.array(values).T
    weights=np.diff(t)/(2*t[-1])
    def mean(x):
        return weights@(x[1:]+x[:-1])
    return dict(lam=lam,m=m,b=b,tau=t[-1],steps=steps,E=E[0],target=target,price=abs(residual),
                drift=max(abs(E-target)),K=mean(K),limit=limit,L=mean(L),Z=max(Z),linear=max(linear),
                error=max(err),constraint=max(defect),edge=max(edge),dmin=min(dmin),
                count=int(sum(sample)),volume=sum(vol[sample]),ampmin=min(amin),
                turns=[min(angle)/(2*math.pi),max(angle)/(2*math.pi)])


def compute():
    return dict(jets=jets(),rows=[radial(lam,m) for m in (16,32) for lam in (16,32,64)])
