"""803. Formal time jets from the vector PDE, raw current and spherical averages."""
import json
from pathlib import Path
from math import factorial
import numpy as np
p=Path(__file__).resolve().parents[1]
def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

# Rows in t, columns in r-r0. Only total order <=6 is read.
def const(x):
    a=np.zeros((7,7))
    a[0,0]=x
    return a
one=const(1.)
def mul(a,b):
    v=const(0.)
    for i,j in zip(*np.nonzero(a)):
        v[i:,j:]+=a[i,j]*b[:7-i,:7-j]
    return v
def power(a,s):
    a0=a[0,0]
    h=a/a0-one
    v=one
    for k in range(6,0,-1):
        v=one+((s-k+1)/k)*mul(h,v)
    return a0**s*v
def inner(a,b):
    return sum(mul(x,y) for x,y in zip(a,b))
def times(a,X):
    return np.array([mul(a,x) for x in X])
def dr(X):
    v=np.zeros_like(X)
    v[:,:,:-1]=X[:,:,1:]*np.arange(1,7)
    return v
def dt(X):
    v=np.zeros_like(X)
    v[:,:-1,:]=X[:,1:,:]*np.arange(1,7)[:,None]
    return v
def terms(N):
    G=dr(N)
    V=dt(N)
    X=one+inner(G,G)
    Y=one-inner(V,V)
    Z=inner(G,V)
    D=mul(X,Y)+mul(Z,Z)
    return G,V,X,Y,Z,D

def jet(a,v0,r,s):
    R=const(r)
    R[0,1]=1.
    inv=power(R,-1)
    v=const(v0*np.exp(-r*r/(2*s*s)))
    for i in range(1,7):
        v[0,i]=-(r*v[0,i-1]+(v[0,i-2] if i>1 else 0))/(s*s*i)
    N=np.zeros((3,7,7))
    N[0]=one
    N[2,1]=v[0]
    N[1,1]=a*power(one-mul(v,v),.5)[0]
    for j in range(4):
        G,V,X,Y,Z,D=terms(N)
        v2=2*times(Z,dr(V))+times(Y,dr(G))+2*times(mul(D,inv),G)
        v2+=times(2*mul(Z,Z)+mul(Y,X-one)-mul(X,one-Y),N)
        N[:,j+2]=times(power(X,-1),v2)[:,j]/((j+2)*(j+1))
    G,V,X,Y,Z,D=terms(N)
    L=times(power(D,-.5),times(Y,G)+times(Z,V))
    j=mul(N[1],L[0])-mul(N[0],L[1])
    return dict(a=a,v=v0,r=r,s=s,current=[float(j[k,0]*factorial(k)) for k in range(6)],
                third=float(N[2,3,0]*6),unit=float(max(abs((inner(N,N)-one)[:6,0]))))

def jets():
    return [jet(a,v,r,s) for a in (1/3,.6,.8) for v in (-.5,.5)
            for r in (.5,1.,2.) for s in (.75,1.,1.5)]

def matrices():
    err=[]
    rad=[]
    for f in (-.7,.3,.81):
        c=np.cos(f)
        for q in (-.7,1.3):
            for mer in (0.,.9,-2.):
                P=np.array([mer,q/c])
                L=1+q*q/(c*c)
                A=1+mer*mer/L
                K=np.array([0.,c])
                k=1.6
                Z=np.array([k,-q*mer*k/(c*L)])
                for rank in (0,1,2):
                    G=np.column_stack(([.1,.7] if rank else [0,0],[.4,.9] if rank==2 else [0,0],Z))
                    C=np.eye(2)+G @ G.T
                    h=np.sqrt(np.linalg.det(C)+P @ C @ P)
                    V=C @ P/h
                    M=C-np.outer(V,V)
                    d=np.sqrt(np.linalg.det(M))
                    La=d*np.linalg.inv(M)
                    S=-G.T @ P
                    rhs=(G[:,:2]**2).sum()+np.linalg.det(G[:,:2])**2
                    err.extend([np.linalg.norm(La @ V-P),abs(h*d-np.linalg.det(C)),
                                abs(h*(d-Z @ La @ Z)+S[2]**2-1-rhs)])
                    if rank:
                        continue
                    rad.append([h,d-Z @ La @ Z,S[2]])
                    B=(1-S @ S)/h
                    U=Z @ La @ Z
                    area=2*np.sin(f)*(V[1]*Z[0]-V[0]*Z[1])
                    err.extend([np.linalg.norm(G.T @ La @ K),abs(K @ V-q*B),abs(S[2]+mer*k/L),
                                abs(h*h-A*(L+k*k)),abs(1-S @ S-A*(1-V[0]**2)),
                                abs(area-2*q*A*np.tan(f)*k/h)])
                    # curvature of level and transverse derivative of log k
                    div=1.4
                    dk=.8
                    der=lambda x:A*x*x/np.sqrt(A*(L+x*x))
                    grad=(der(k*np.exp(dk*1e-5))-der(k*np.exp(-dk*1e-5)))/2e-5
                    err.extend([abs(-U*div-area/q+A*k*(k*div+2*np.tan(f))/h),
                                abs(grad-U*dk-U*L*dk/(L+k*k))])
    H,T,S=np.mean(rad,axis=0)
    return dict(err=float(max(err)),wrong=float(H*T+S*S-1))

def gaussian(m,r):
    n=.5*np.exp(-r*r/m)
    c=np.sqrt(1-n*n)
    f_r=-2*r*n/(m*c)
    q=.75
    phi_t=q/(c*c*np.sqrt(1+q*q/(c*c)+f_r*f_r))
    tt=-1/(1-(c*phi_t)**2)
    rr=1/(1+f_r*f_r)
    residual=rr*(4*r*r/m**2-2/m)-2+tt*(c*phi_t)**2+rr*f_r*f_r
    return float(residual/(4*r*r/m**2))

def angular(n,u,k):
    y,w=np.polynomial.legendre.leggauss(n)
    x=y[:,None]/2
    w=w[:,None]/4
    az=np.arange(64)*np.pi/32
    d=1-4*x*x
    l=-8*x/d**2
    chi=np.exp(1-1/d)
    dc=chi*l
    dd=chi*(l*l-8/d**2-128*x*x/d**3)
    avg=lambda h:float(np.sum(w*np.mean(h,axis=1,keepdims=True)))
    a,r=.6,2.
    b2=1-a*a
    def trial(m):
        h=k*np.cos(m*az)
        v=u+chi*h
        P=v/np.sqrt(b2*(1-v*v))
        lap=((1-x*x)*dd-2*x*dc-m*m*chi/(1-x*x))*h/r**2
        norm=((1-x*x)*(dc*h)**2+(m*k*chi*np.sin(m*az))**2/(1-x*x))/r**2
        D=b2*(1-v*v)
        extra=u/np.sqrt(b2*(1-u*u))
        var=avg(P*P)+.5*extra**2-(avg(P)+.5*extra)**2
        return avg(D*lap+2*b2*v*norm-(1-D)*v),np.sort(v,axis=1),var
    f,v,s=trial(1)
    g,z,t=trial(3)
    return dict(n=n,u=u,k=k,delta=g-f,formula=2*b2*u*k*k*8*avg(chi**2/(1-x*x))/r**2,
                err=float(max(np.max(abs(v-z)),abs(s-t))),var=s)

def compute():
    return dict(jets=jets(),matrix=matrices(),profile=[[gaussian(m,r) for r in (6,12)] for m in (1,2)],
        shell=[angular(n,u,k) for n in (96,192) for u,k in ((.4,.2),(-.4,-.2),(0.,.2),(.4,0.))])
