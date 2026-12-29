"""Pointwise dual at fixed N. Azimuth in radians. All positive tests use only initial data."""
import math,sys,json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from functools import lru_cache

a=.25
b=math.sqrt(1.-a*a)
HERE=Path(__file__).resolve().parent
OLD=[.95,.62,9.5,2.3,13.5,3.6]
@lru_cache(None)
def axis(num):
    x,w=leggauss(num)
    return 4.5*(1+x),w*4.5

def angles(r,z,Q):
    t,p,A,d,B,l=Q
    u=t*np.exp(-.5*((r/A)**2+(z/d)**2))
    E=p*np.exp(-.5*((r/B)**2+(z/l)**2))
    return u,z*E,-r*u/(A*A),-z*u/(d*d),-z*r*E/(B*B),E*(1.-(z/l)**2)

def arrays(r,z,Q):
    u,phi,x,y,k,l=angles(r,z,Q)
    c=np.cos(u)
    d=1.+x*x+y*y
    e=1.+c*c*(k*k+l*l)
    f=c*(x*k+y*l)
    C=d*e-f*f
    Y0=-b*y
    Y1=c*(a-b*l)
    m=d*Y1-f*Y0
    H0=C*(1.-Y0**2/d)
    D=H0-m*m/d
    return d,e,f,C,Y0,Y1,m,H0,D,u,phi,x,y,k,l

def evaluate(Q,num=72,fast=False):
    x,w=axis(num)
    R=max(Q[2],Q[4]);L=max(Q[3],Q[5])
    r=x[:,None]*R;z=x*L
    weights=4*np.pi*R*L*r*(w[:,None]*w)
    d,e,f,C,Y0,Y1,m,H0,D,u,phi,x,y,k,l=arrays(r,z,Q)
    if D.min()<=0:raise ArithmeticError('null')
    avg=lambda h:float((weights*h).sum())
    win=avg(b-np.sqrt(D))
    winpos=avg(b-np.sqrt(H0-np.maximum(m,0.)**2/d))
    if fast:return win,winpos
    p0=(e*Y0-f*Y1)/np.sqrt(D)
    p1=m/np.sqrt(D)
    pz=-p0*y-p1*l*np.cos(u)
    W=C/np.sqrt(D)-b-a*p1*np.cos(u)
    return dict(gap=win,positive=winpos,minimum=float(m.min()),D=float(D.min()),
                W=avg(W),P=avg(pz),ratio=win/avg(W),edge=avg(np.where(m<0,1.,0.)))

if __name__=='__main__':print(evaluate(OLD))

def response(m,d,H0,delta):
    x=m/d
    g=.5*(x+np.hypot(x,delta*(a-x)))
    return g,H0-d*g*g

def smooth_cost(Q,delta,num=80):
    x,w=axis(num)
    R=max(Q[2],Q[4]);L=max(Q[3],Q[5])
    r=x[:,None]*R;z=x*L
    weights=4*np.pi*R*L*r*(w[:,None]*w)
    avg=lambda h:float((weights*h).sum())
    d,e,f,C,Y0,Y1,m,H0,D,u,phi,x,y,k,l=arrays(r,z,Q)
    g,Dg=response(m,d,H0,delta)
    Yg=f*Y0/d+g
    p0=(e*Y0-f*Yg)/np.sqrt(Dg)
    p1=d*g/np.sqrt(Dg)
    pz=-p0*y-p1*l*np.cos(u)
    W=C/np.sqrt(Dg)-b-a*p1*np.cos(u)
    exact=avg(b-(H0-m*g)/np.sqrt(Dg))
    if abs(exact-(b*avg(pz)-avg(W)))>1.e-6:raise ArithmeticError('pointwise')
    return dict(gap=exact,g_min=float(g.min()),speed_min=float(np.hypot(Y0,Yg).min()),
        q_min=float((np.cos(u)*p1).min()),D_min=float(Dg.min()),W=avg(W),P=avg(pz))

def seed(r,z,Q,delta):
    d,e,f,C,Y0,Y1,m,H0,D,u,phi,x,y,k,l=arrays(r[:,None],z,Q)
    g,Dg=response(m,d,H0,delta)
    Yg=f*Y0/d+g
    if np.min(Dg)<=0 or g.min()<=0:raise ValueError('initial data')
    cu,su,cp,sp=np.cos(u),np.sin(u),np.cos(phi),np.sin(phi)
    return np.stack((cu*cp,cu*sp,su,-Y0*su*cp-Yg*sp,-Y0*su*sp+Yg*cp,Y0*cu),axis=-1)
