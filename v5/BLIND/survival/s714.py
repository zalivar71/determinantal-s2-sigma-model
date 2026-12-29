from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial.polynomial import polyval
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
a=.6
b=.8
height=.12


def encode(d):
    return json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+'\n'


def norm(x):
    return float(np.max(np.abs(x)))


def algebra():
    rng=np.random.default_rng(714)
    vals=[]
    for scale in np.geomspace(.02,2.,10):
        for _ in range(100):
            G=rng.normal(size=(2,3))*scale
            P=rng.normal(size=2)*scale
            g=np.sum(G*G)
            B=np.cross(*G)
            h=B @ B
            U=P @ P
            S=-G.T @ P
            C=np.eye(2)+G @ G.T
            H=math.sqrt(np.linalg.det(C)+P @ C @ P)
            X=np.column_stack([C @ P/H,G])
            metric=np.diag([-1.,1.,1.,1.])+X.T @ X
            d=math.sqrt(-np.linalg.det(metric))
            direct=d*np.linalg.inv(metric)
            defect=(g*np.eye(3)-G.T @ G+np.outer(B,B))/H
            predicted=(np.eye(3)-np.outer(S,S))/H+defect
            c=H*H-1-S @ S
            hi=(c+math.sqrt(c*c-4*S @ S))/2
            lo=(S @ S)/hi
            w=H-a*P[0]-b
            vals.append([norm(predicted-direct[1:,1:]),abs(d-(1+g+h)/H),
                         norm(direct[0]+np.r_[H,S]),max(0.,lo-U,U-hi,lo-g,g+h-hi,
                         P[0]-math.sqrt(hi),2*lo/H-np.trace(defect),
                         np.trace(defect)-2*hi/H,(g+h)/H-2*w/b,a*(math.sqrt(hi)-P[0])-w)])
    def swap(q,k):
        H=math.sqrt((1+q*q)*(1+k*k))
        d=(1+k*k)/H
        return [H,-q*k,d,(d-1/d)/H,.5-q]
    return dict(errors=np.max(vals,axis=0).tolist(),pairs=[swap(.5,.2),swap(.2,.5)])


def gamma(delta,n):
    # z gamma'' + gamma' = -sin(gamma)
    r=[delta]
    s=[math.sin(delta)]
    c=[math.cos(delta)]
    for j in range(1,n+1):
        r.append(-s[-1]/(j*j))
        s.append(sum(k*r[k]*c[j-k] for k in range(1,j+1))/j)
        c.append(-sum(k*r[k]*s[j-k] for k in range(1,j+1))/j)
    z=np.linspace(0.,height**2,201)
    err=norm(polyval(z,[j*j*r[j] for j in range(1,n+1)])+np.sin(polyval(z,r)))
    return r,[(float(j==0)-v)/(j+1)**2 for j,v in enumerate(c)],err


def step(x):
    z=-1/x+1/(1-x)
    tail=np.exp(-np.abs(z))
    return height*np.where(z<0,tail,1.)/(1+tail),height*tail*(x**-2+(1-x)**-2)/(1+tail)**2


def test(delta,n,order):
    r,pr,err=gamma(delta,order)
    v,w=roots_legendre(n)
    v=(1+v)/2
    w=w/2
    f,p1=step(v)
    u=np.r_[1+v,2+2*v,5-v]
    weights=np.r_[w,2*w,w]
    f=np.r_[f,np.full(n,height),f]
    slopes=np.r_[p1,np.zeros(n),-p1]
    uv=u[:,None]+u
    z=f[:,None]*f
    P=z*polyval(z,pr)
    cos=np.cos(polyval(z,r))
    sin=np.sin(polyval(z,r))
    l=slopes[:,None]
    m=slopes
    C=np.sqrt(1-4*l*l)
    D=C.T
    J=(C+D)/2
    V=(C-D)/2

    def read(c,s):
        Q1=(l+m*c)/J
        Q2=m*s/J
        K1=(l-m*c)/J
        K2=-m*s/J
        k2=K1*K1+K2*K2
        S=-Q1*K1-Q2*K2
        H=np.sqrt(1+k2+Q1*Q1+Q2*Q2+S*S)
        d=(1+k2)/H
        return 1-d,max(norm(H-1/J),norm(S-V/J),norm(d-J-(l*l+m*m-2*l*m*c)/J))
    ref,e0=read(1.,0.)
    actual,e1=read(cos,sin)
    weight=weights[:,None]*weights
    flux=(ref-actual)*J*weight/2
    t=uv/2
    plateau=float(np.sum(flux[t<=2.25]))
    final=float(np.sum(flux))
    zeroth=float(np.sum(flux*(6-t)))
    moment=float(np.sum(flux*(36-t*t)/2))
    prediction=-float(np.sum(P*weight))/4
    top=height**2*float(polyval(height**2,pr))
    early=[]
    for width in (.2,.1):
        x=width*v[:,None]
        y=(width-x)*v
        h1,k1=step(x)
        h2,k2=step(y)
        measure=(width-x)*k1*k2*w[:,None]*w
        angle=polyval(h1*h2,r)
        early.append(float(np.sum(measure*np.sin(angle/2)**2)/np.sum(measure)))
    return dict(angle=delta,n=n,order=order,eq=err,fields=max(e0,e1),J=float(np.min(J)),
                maxPi=float(np.max(2*np.abs(slopes)/(1+np.sqrt(1-4*slopes**2)))),
                Q=float(weights @ slopes),plateau=plateau,top=top,final=final,mean=zeroth,
                moment=moment,prediction=prediction,early=early)


def compute():
    return dict(a=a,height=height,algebra=algebra(),
                rows=[test(delta,n,order) for delta in (0.,.7,math.pi/2,math.pi)
                      for n,order in ((64,12),(112,18))])
