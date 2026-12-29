"""Three finite quadratures on the interaction regions, no field integration."""
from pathlib import Path
import math
import json
import numpy as np


def encode(obj):
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n'


def coeff(z):
    h=1-z*z
    k=math.atanh(z)
    f=.25+3/8*(h+h*h*k/z)
    p=3/8*(-2*z-4*h*k+h/z-h*h*k/(z*z))
    return np.array([-2*f-z*p,p])


def roots():
    out=[]
    for j in [1,0]:
        lo,hi=.001,.9999
        for _ in range(55):
            z=(lo+hi)/2
            E,P=coeff(z)
            if E-j*P<0:
                lo=z
            else:
                hi=z
        out.append(z)
    return out


def profile(x,delta):
    y=1/(1-x*x)
    h=np.sqrt(delta)*np.exp(1-y)
    l=-2*x*y*y
    return h,h*l/delta,h*(l*l-2*y*y-8*x*x*y**3)/(delta*delta)


def derivatives(prof,r,sgn):
    # F=-A(t-r-R1)/r or G=B(t+s-R2)/s
    a,b,c=prof
    val=sgn*a/r
    ft=sgn*b/r
    fr=(b-val)/r
    tt=sgn*c/r
    tr=(c-ft)/r
    rr=tt-2*fr/r
    return val,ft,fr,tt,tr,rr


def source(f,g,c,r):
    val,_,fr,tt,tr,rr=f
    _,gt,gr,*_=g
    return val*(gr**2-gt**2)-(gt*gt*tt-2*c*gt*gr*tr+gr*gr*(c*c*rr+(1-c*c)*fr/r))


def action(aa,bb,lam,d,y):
    r=(lam+d*y)/2
    s=(lam-d*y)/2
    c=(r*r+s*s-d*d)/(2*r*s)
    a,at,ar=-aa[0]/r,-aa[1]/r,aa[1]/r+aa[0]/r**2
    b,bt,bs=bb[0]/s,bb[1]/s,bb[1]/s-bb[0]/s**2
    U=(ar-at)*(ar+at)
    V=(bs-bt)*(bs+bt)
    Z=c*ar*bs-at*bt
    return np.pi*r*s*(.5*Z*Z-.25*U*V-a*b*Z)


def next_test(aa,bb,r,W):
    f=derivatives(aa,r,-1)
    g=derivatives(bb,r,1)
    def full(sign):
        val,t,x,tt,tx,xx=(b+sign*a for a,b in zip(f,g))
        return val*(x*x-t*t)-(t*t*tt-2*t*x*tx+x*x*xx)
    odd=.5*(full(1)-full(-1))
    direct=2*np.pi*np.sum(W*r*r*g[1]*odd)
    a,b=aa[0],bb[0]
    reduced=8*np.pi*np.sum(W*a*b*((aa[1]**2+bb[1]**2)/r**5-(a*a+b*b)/r**7))
    return [direct,reduced]


def interaction(z,delta,x,w):
    L=4.
    d=L*z
    aa=profile(x[:,None],delta)
    bb=profile(x[None,:],delta)
    lam=L+delta*(x[None,:]-x[:,None])
    I=delta*np.sum(aa[1][:,0]**2*w)
    W=delta**2*np.outer(w,w)
    scale=16*np.pi*I**2/L**3
    total=np.zeros(6)
    h=1.e-19
    for y,weight in zip(x,w):
        r=(lam+d*y)/2
        s=(lam-d*y)/2
        c=(r*r+s*s-d*d)/(2*r*s)
        n=(s*s-r*r-d*d)/(2*r*d)
        q=(s*s-r*r+d*d)/(2*s*d)
        f=derivatives(aa,r,-1)
        g=derivatives(bb,s,1)
        V=weight*np.pi*r*s*W
        SF=V*source(f,g,c,r)
        SG=V*source(g,f,c,s)
        total[:4]+=[np.sum(f[1]*SF),-np.sum(n*f[2]*SF),np.sum(g[1]*SG),-np.sum(q*g[2]*SG)]
        total[4]+=weight*np.sum(W*action(aa,bb,lam+1j*h,d,y).imag)/h
        total[5]+=weight*np.sum(W*action(aa,bb,lam,d+1j*h,y).imag)/h
    total/=scale
    E,P=total[:2]
    beta=P/E if abs(P)<abs(E) else E/P
    boost=(np.array([E,P])-beta*np.array([P,E]))/math.sqrt(1-beta*beta)
    return dict(z=z,delta=delta,scale=scale,pair=total.tolist(),limit=coeff(z).tolist(),
                beta=beta,boost=boost.tolist())


def compute():
    out=[]
    rt=roots()
    for N in [64,96,128]:
        x,w=np.polynomial.legendre.leggauss(N)
        errs=[]
        for z in rt:
            h=1.e-19
            q=z+1j*h
            f=(1-q*q)**2*np.sum(.5*w/(1-q*q*x*x)**3)
            errs.append(max(abs(coeff(z)-np.array([-2*f.real-z*f.imag/h,f.imag/h]))))
        data=[]
        read=[]
        for delta in [.01,.005]:
            aa=profile(x[:,None],delta)
            bb=profile(x[None,:],delta)
            r=(24+delta*(x[None,:]-x[:,None]))/2
            read.append(next_test(aa,bb,r,delta**2*np.outer(w,w)))
            for z in [.2,.65,.96]:
                data.append(interaction(z,delta,x,w))
        out.append(dict(N=N,root_error=errs,rows=data,next_probe=read))
    return dict(roots=rt,tests=out)


def fine():
    out=[]
    for N in [160,192,256]:
        x,w=np.polynomial.legendre.leggauss(N)
        for delta in [.01,.005]:
            aa=profile(x[:,None],delta)
            bb=profile(x[None,:],delta)
            r=(24+delta*(x[None,:]-x[:,None]))/2
            val=next_test(aa,bb,r,delta**2*np.outer(w,w))
            out.append(dict(N=N,delta=delta,direct=val[0],reduced=val[1]))
    return out


def weak():
    out=[]
    h=1e-19
    for N in [96,128,160]:
        x,w=np.polynomial.legendre.leggauss(N)
        for delta in [.01,.005]:
            aa=profile(x[:,None],delta)
            bb=profile(x[None,:],delta)
            r=(24+delta*(x[None,:]-x[:,None]))/2
            W=delta**2*np.outer(w,w)
            reduced=next_test(aa,bb,r,W)[1]
            def vary(sign):
                rad=r+1j*h/2
                val=(bb[0]-sign*aa[0])/rad
                t=(bb[1]-sign*aa[1])/rad
                dr=(bb[1]+sign*aa[1]-val)/rad
                X=(dr-t)*(dr+t)
                return -2*np.pi*np.sum(W*(rad**2*(X*X/8-val**2*X/2)).imag)/h
            out.append(dict(N=N,delta=delta,weak=(vary(1)-vary(-1))/2,reduced=reduced))
    return out
