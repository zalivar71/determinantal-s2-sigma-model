"""Finite checks for 800. No simulation of evolution or estimate of I."""
from pathlib import Path
import numpy as np
import json
p=Path(__file__).resolve().parents[1]
pi=np.pi

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jets(a):
    b=np.sqrt(1-a*a)
    Cg=np.sqrt(2/b+1/b**2)
    Ca=10*(1+Cg)**2
    gaps=[]
    speeds=[]
    ratios=[]
    for rank in range(3):
        for size in (.01,.3,1.,10.,100.):
            for n in (0.,.4,.91,1.):
                for sign in (-1,0,1):
                    records=[]
                    for d in (-1,1):
                        G=size*np.array([[1.,-.7,.45],[.23,1.,.31]])*(np.arange(2)<rank)[:,None]
                        G[1]*=d
                        K=np.array([np.sqrt(1-n*n),0.])
                        A=a*K
                        C=np.eye(2)+G @ G.T
                        if sign:
                            P=sign*np.array([1.13,-.41*d])
                        else:
                            P=np.sqrt(np.linalg.det(C-A[:,None]*A)) * np.linalg.solve(C-A[:,None]*A,A)
                        h=np.sqrt(np.linalg.det(C)+P @ C @ P)
                        V=C @ P/h
                        M=C-np.outer(V,V)
                        det=np.sqrt(np.linalg.det(M))
                        L=det*np.linalg.inv(M)
                        w=h-A @ P-b
                        J=-G.T @ L @ (V-A)
                        S=-G.T @ P
                        alt=((h-A @ P)*S+G.T @ (np.linalg.det(C)*np.linalg.solve(C,A)))/h
                        B=np.linalg.norm(np.cross(G[0],G[1]))
                        fz=G[0,2]/K[0] if n<.5 else 0.
                        r=w-b*(S[2]+a*fz/b)-a*(K @ G[:,2]-fz)
                        right=w-b*S[2]-a*K @ G[:,2]
                        e=J/np.linalg.norm(J) if np.linalg.norm(J)>1.e-10 else np.array([0.,0.,1.])
                        X=G-np.outer(G @ e,e)
                        U=w-J @ e
                        den=1+h
                        gaps.extend([abs(h-det-P @ V)/den,np.linalg.norm(P-L @ V)/den,
                                     np.linalg.norm(alt-J)/den,abs(r-right)/den,
                                     max(0.,-r,-U,b*(np.sqrt(np.linalg.det(np.eye(2)+X @ X.T))-1)-U)/den,
                                     max(0.,B-Ca*np.sqrt(max(0.,w*(w-np.linalg.norm(J)))))/den])
                        if not sign:
                            gaps.append(np.linalg.norm(J)/den)
                        if w>1.e-10:
                            speeds.append(np.linalg.norm(J)/w)
                            ratios.append(B/np.sqrt(w*max(1.e-20,w-np.linalg.norm(J))))
                        records.append(np.r_[w,J,S,B,r])
                    gaps.append(max(abs(records[0]-records[1]))/den)
    return dict(a=a,err=float(max(gaps)),speed=float(max(speeds)),ratio=float(max(ratios)),bound=float(Ca))

def bump(x):
    h=np.exp(1-1/(1-x*x))
    return h,-2*x*h/(1-x*x)**2

def disk(m):
    # r,z in a cylinder. Integrate the azimuth exactly.
    x,w=np.polynomial.legendre.leggauss(m)
    r=(1+x[:,None])/2
    z=x[None,:]
    u,v=bump(r)
    h,k=bump(z)
    g=u*h
    gr=v*h
    gz=u*k
    weight=pi*r*w[:,None]*w[None,:]
    out=[]
    for s,t,phase in ((1,1,0),(-1,1,0),(1,1,.71),(1,-1,0),(0,1,0),(1,0,0)):
        n=.5*s*g
        f=t*z*g+phase
        c=np.sqrt(1-n*n)
        N=np.stack([c*np.cos(f),c*np.sin(f),n],axis=-1)
        K=np.cross([0.,0.,1.],N)
        def derivative(dn,df):
            return K*df[...,None]+np.stack([-n*dn*np.cos(f)/c,-n*dn*np.sin(f)/c,dn],axis=-1)
        Nr=derivative(.5*s*gr,t*z*gr)
        Nz=derivative(.5*s*gz,t*(g+z*gz))
        area=np.sum(N*np.cross(Nr,Nz),axis=-1)
        # dx projection and x give cos^2 with average 1/2
        T=np.sum(weight*r*n*area)
        period=-np.sum(weight*np.sum(K*Nz,axis=-1))
        expected=s*s*t*np.sum(weight*g**3)/6
        out.append(list(map(float,[T,period,expected])))
    return dict(m=m,rows=out)

def cube(m):
    a,b,k=.6,.8,1.5
    x,w=np.polynomial.legendre.leggauss(m)
    f,g=bump(x)
    X,Y,Z=np.ix_(f,f,f)
    psi=X*Y*Z
    weight=w[:,None,None]*w[None,:,None]*w[None,None,:]
    avg=lambda h:float(np.sum(h*weight))
    zeta=psi/avg(psi)
    G=[g[:,None,None]*Y*Z,X*g[None,:,None]*Z,X*Y*g[None,None,:]]
    norm=sum(v*v for v in G)
    C=avg(G[2]**2)
    limit=(b**3*k*k+avg(norm)/C/b)/(2*k)
    rows=[]
    def price(h,norm2):
        return np.sqrt((1+norm2)*(1+(a/b+h)**2))-1/b-a*h
    for s in (-1,1):
        for ep in (.125,.0625,.03125):
            h=-ep*k*G[2]
            P=[-ep*avg((a/b+h)*v) for v in G]
            add=s*ep**2*k*C*zeta
            Q=avg(h)+avg(add)
            cost=avg(price(add,0.))
            W=avg(price(h,ep**2*norm))+cost
            rows.append(dict(s=s,ep=ep,p=P,q=Q,w=W,addition=cost,ratio=W/P[2]))
    return dict(m=m,C=C,limit=limit,rows=rows)

def compute():
    return dict(jets=[jets(a) for a in (1/3,.6,.8)],disk=[disk(m) for m in (64,128)],
                cube=[cube(m) for m in (48,72)])
