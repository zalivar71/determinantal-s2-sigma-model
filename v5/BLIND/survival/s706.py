"""FP64, original current and an independent radial tangent evolution."""
from pathlib import Path
import json
import numpy as np


def encode(obj):
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n'


def jets(a):
    b=np.sqrt(1-a*a)
    m=a/b
    rng=np.random.default_rng(706)
    eta=np.diag([-1.,1.,1.,1.])
    err=np.zeros(4)
    for _ in range(64):
        f,theta=rng.uniform(-.35,.35),rng.uniform(-np.pi,np.pi)
        du,df=rng.uniform(-.12,.12,(2,4))
        dt=(np.eye(4)[0]+a*du)/b
        xi=du/b+m*np.eye(4)[0]
        T=np.eye(4)
        T[0]=dt
        n=np.array([np.cos(f)*np.cos(theta),np.cos(f)*np.sin(theta),np.sin(f)])
        nf=np.array([-np.sin(f)*np.cos(theta),-np.sin(f)*np.sin(theta),np.cos(f)])
        nt=np.cross([0.,0.,1.],n)
        dn=np.outer(df,nf)+np.outer(xi,nt)
        old=np.linalg.solve(T.T,dn)
        g=eta+old @ old.T
        G=eta+np.outer(du,du)+np.outer(df,df)-np.sin(f)**2*np.outer(xi,xi)
        P=-np.sqrt(-np.linalg.det(g))*np.linalg.solve(g,old)
        J=np.cross(n,P)
        PJ=-np.sqrt(-np.linalg.det(G))*np.linalg.solve(G,dn)
        JJ=np.cross(n,PJ)
        j=J[0,0]+1j*J[0,1]
        q=J[0,2]
        ell=P[0]@nf
        err=np.maximum(err,[np.max(abs(G-T.T @ g @ T)),
                            abs(j+np.exp(1j*theta)*(q*np.tan(f)+1j*ell)),
                            np.max(abs(JJ-dt[0]*np.linalg.solve(T,J))),
                            abs(P[0,2]-ell*np.cos(f))])
    return err.tolist()


def shell(r,c,vol):
    z=(r-c)*2
    f=np.zeros_like(z)
    i=abs(z)<1
    f[i]=np.exp(-1/(1-z[i]**2))
    return f/np.sum(vol*f)


def evolution(a,h,mode):
    b=np.sqrt(1-a*a)
    m=a/b
    eps=.07
    wide=mode=="wide"
    L=h if wide else 2*h
    M=L*h
    r=np.arange(3*h+1)/h
    vol=4*np.pi*r*r/h
    F=shell(r,1,vol)
    G=shell(r,2.25,vol)
    k=np.arange(1,int(((2.8 if wide else .625)*h)*L/np.pi)+1)*np.pi/L
    om=np.hypot(a,b*k)
    rows=[]
    for sign in [1,-1]:
        p=F+sign*G
        W=np.sqrt(1+m*m+(eps*p)**2)-1/b
        trans=(-4*np.pi/h)*np.fft.rfft(r*p,n=2*M)[1:1+len(k)].imag/k
        vals=[]
        for t in (16,32,64,128,256):
            if mode=="first":
                spec=(-1j*np.exp(1j*a*t))*(np.cos(om*t)+1j*(a/om)*np.sin(om*t))*trans
            else:
                spec=-np.exp(1j*a*t)*((a/om)*np.sin(om*t)+1j*np.cos(om*t))*trans
            for y in (0,1):
                R=y*np.sqrt(b*t)
                j=np.sum(k*k*np.sinc(k*R/np.pi)*spec)/(2*np.pi*L)
                phase=3*np.pi/4-m*y*y/2
                scaled=j*(2*np.pi*b*t/m)**1.5*np.exp(1j*phase)
                vals.append(dict(t=t,y=y,j=[j.real,j.imag],scaled=[scaled.real,scaled.imag]))
        rows.append(dict(sign=sign,integral=np.sum(vol*p),W=np.sum(vol*W),values=vals))
    return dict(h=h,rows=rows,overlap=np.max(abs(F*G)))


def compute(mode="wide"):
    return [dict(a=a,jets=jets(a),grids=[evolution(a,h,mode) for h in ((512,1024) if mode=="wide" else (256,512))]) for a in (.6,.8)]
