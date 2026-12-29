import json
from pathlib import Path
import math
import cmath
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_legendre,j0

pi=math.pi
a=.5
s2=1-a*a


def encode(obj):
    return json.dumps(obj,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+'\n'


def coeff(k):
    w2=1-k*k
    def fun(b):
        u=k*k*(1-b*b)/w2
        return (1-b*b)*(2+u)/(s2*(1+u)**1.5)+b*b/math.sqrt(1+u)
    J=2*quad(fun,-1,1,epsabs=1e-12,epsrel=1e-12)[0]/k
    return [J,4*w2/(k*s2),math.sqrt(J*k**3/(4*w2))]


def grid(k,n,correct):
    X=np.linspace(-24,24,n+1)/k
    d=1/np.cosh(k*X)
    b=np.tanh(k*X)
    w=math.sqrt(1-k*k)
    J=np.zeros(4)
    for t in (np.arange(n//4)+.5)*(8*pi/n):
        l=math.sin(t)/w
        r=math.cos(t)
        F=1+(k*l*d)**2
        Ft=2*k*k*l*r*d*d
        z=1-2*l*(l+1j*r)*d*d/F
        zt=-2*d*d*((2*l*r+1j*(r*r-w*w*l*l))/F-l*(l+1j*r)*Ft/F**2)
        ht=-2*d*b*(r/F-l*Ft/F**2)
        mixed=((zt+1j*z).conj()*zt).real+ht*ht
        energy=abs(zt)**2+ht*ht
        C=2/F-1
        S=2*k*l*d/F
        Ye=mixed/C
        Yh=-2*b*r*d/F
        H=1-a*a*C*C
        tx=-k*b*S
        tt=2*k*r*d/F
        Bx=a*a*tx*((C*C-S*S)/H-2*a*a*(C*S)**2/H**2)
        g=X*S/s2
        comm_e=(1/s2-1/H)*C+(1+s2 if correct else 2)*g*tx/H
        comm_h=-(s2/H)*(2*X*C*tt/s2-g*2*a*a*C*S*tt/H)
        bad=Ye*comm_e+Yh*comm_h
        values=np.array([energy+(1/s2-1)*Ye*Ye,mixed/s2,bad+Ye*Bx*g,bad])
        J+=np.trapezoid(values,X,axis=1)*4/n
    sf=-2*d*b
    cf=1-2*d*d
    g=2*X*d
    I=-4/k**2
    probes=[]
    for U,W in ((0*g,g),(s2*g*sf,g*cf)):
        probes.append([float(np.trapezoid(2*d*d*U/s2+sf*W,X)/I),
                       float(np.trapezoid(U,X))])
    return dict(n=n,J=J.tolist(),probes=probes)


def field(nu,t,r):
    x,w=roots_legendre(96)
    r=np.asarray(r)
    u=(t-r[...,None])*(1+x)/2
    y=np.sqrt((t-u-r[...,None])*(t-u+r[...,None]))
    val=2/nu*np.sin(nu*u)*j0(y)
    return (t-r)*(val @ w)/2


def ray(k,nu,j):
    t=j*pi/nu
    x,w=roots_legendre(160)
    r=(x+1)*t/2
    F=field(nu,t,r)
    xi=[0.,.7]
    if nu>1+1e-9:
        xi.append(math.sqrt(nu**2-1))
    vals=[]
    for p in xi:
        chi=math.sqrt(1+p*p)
        def pred(u):
            return 4/nu*cmath.exp(1j*chi*(t-u))*math.sin(nu*u)
        target=quad(pred,0,t,complex_func=True,epsrel=1e-12,epsabs=1e-12)[0].imag/chi
        actual=float(t*(w@(F*np.cos(p*r))))
        vals.append([p,actual,target])
    edge=[float(field(nu,t,t-dr)/dr**2) for dr in (.02,.005)]
    return dict(j=j,t=t,independent=-t*k/(1-k*k),z=-k/(1-k*k)*math.sin(nu*t)/nu,
                edge=edge,read=vals)


def compute(correct=True):
    root=brentq(lambda k:coeff(k)[2]-1,.3,.8,xtol=1e-14)
    rows=[]
    for k in (.3,root,.8):
        J,C,nu=coeff(k)
        rows.append(dict(k=k,J=J,C=C,nu=nu,grid=[grid(k,n,correct) for n in (512,1024)],
                         rays=[ray(k,nu,j) for j in (1,2)]))
    return dict(a=a,rows=rows)
