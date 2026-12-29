from pathlib import Path
import math
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss

p = Path(__file__).resolve().parents[1]
n, m = 3, 2
A = 4*np.pi*n
Cn = 4*np.pi**2/(n*n*np.sin(np.pi/n))
d = A/(n*n*Cn)
ell0 = np.sqrt(d)
angle = 2*np.pi*m/n


def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2,default=float)+'\n'


def period(e,nodes):
    root = lambda z: .5*z*z-np.log(z)-e
    lo = brentq(root,np.exp(-e-1),1.,xtol=5.e-15)
    hi = brentq(root,1.,2+2*np.sqrt(e),xtol=5.e-15)
    alpha,ww = nodes
    z = lo+.5*(hi-lo)*(1-np.cos(alpha))
    return float((hi-lo)*np.dot(ww,np.sin(alpha)/np.sqrt(-2*root(z)))),lo,hi


def solve(count,N,quad):
    node,w = leggauss(count)
    nodes = (.5*np.pi*(node+1),.5*np.pi*w)
    fun = lambda e: period(e,nodes)[0]-angle
    low,high = .55,.60
    while fun(high)>0 and high<10:
        low,high = high,2*high-.5
    e = brentq(fun,low,high,xtol=2e-12)
    total,lo,hi = period(e,nodes)
    sol = solve_ivp(lambda t,y:[y[1],1/y[0]-y[0],1/y[0]**2],
                    [0,angle],[hi,0,0],method='DOP853',rtol=1e-11,atol=1e-13,
                    t_eval=np.linspace(0,angle,N+1))
    if not sol.success:
        raise ValueError('trajectory')
    z,q,u = sol.y
    U = ell0*np.exp(1j*sol.t)/z
    U1 = ell0*np.exp(1j*sol.t)*(-q+1j*z)
    B = U**n
    B1 = n*U**(n-1)*U1
    B2 = n*(n-1)*U**(n-2)*U1**2-n*d*U**n/abs(U)**2
    close = max(abs(B[0]-B[-1]),abs(B1[0]-B1[-1]),abs(q[-1]),abs(z[-1]-hi))
    energy = max(abs((q*q+z*z)/2-np.log(z)-e))
    out = dict(nodes=count,N=N,quad=quad,e=e,bracket=[low,high],zmin=lo,zmax=hi,
               angle=total,D=u[-1],close=close,energy=energy,
               gap=min(abs(np.exp(-1j*angle*(j+1))-1) for j in range(-n,n-1) if j!=-1))
    z,U,B,B1,B2 = (v[:-1] for v in (z,U,B,B1,B2))
    def diff(y):
        return z*z*N/(12*angle)*(np.roll(y,2)-8*np.roll(y,1)+8*np.roll(y,-1)-np.roll(y,-2))
    def mean(y):
        return np.sum(y/z**2)/np.sum(1/z**2)
    a,b = (B1/B).real,(B1/B).imag
    # Quadrature on the transverse disk in the moving target frame.
    v,w = leggauss(quad)
    v,w = (v+1)/2,w/2
    rad = abs(U)[:,None]*v/(1-v)
    mu = 2*np.pi*rad*abs(U)[:,None]*w/(1-v)**2
    S = 2/( (v/(1-v))**n + ((1-v)/v)**n )
    Su,Sv = S*a[:,None],S*b[:,None]
    P = np.sum(mu*(Su*Su+Sv*Sv),axis=1)
    M = np.zeros(N,dtype=complex)
    for alpha in np.arange(16)*2*np.pi/16:
        h = n*S/rad
        ca,sa = np.cos(alpha),np.sin(alpha)
        h1 = h*(ca*Su-sa*Sv)
        h2 = h*(sa*Su+ca*Sv)
        M += np.sum(mu*rad*ca*(h1+1j*h2),axis=1)/16
    err = max(abs(A-P+2*diff(M)))/A
    tail = mean(abs(B2)**2)/4
    def shell(t):
        R = 1.e4
        ZZ = R*np.exp(2j*np.pi*np.arange(16)/16)
        p0 = B[:,None]+.5*t*B1[:,None]*ZZ
        p1 = B1[:,None]+.5*t*B2[:,None]*ZZ
        val = p0/ZZ**3
        du = p1/ZZ**3
        dx = .5*t*B1[:,None]/ZZ**3-3*val/ZZ
        return float(mean(np.mean(R**4*(abs(du)**2+abs(dx)**2)/(1+abs(val)**2)**2,axis=1)))
    out.update(balance=mean(P)/A,minimum=min(P)/A,maximum=max(P)/A,
               center=err,drop=max(abs(A-P))/A,tail=tail,
               tail_fd=mean(abs(diff(diff(B)))**2)/4,shell=shell(1),start=shell(0),
               samples=[[float(vv) for vv in row] for row in
                        zip(u[:-1:16],abs(U[::16]),P[::16]/A,M.real[::16],M.imag[::16])])
    return out


def compute():
    fraction=(1.5-(1-1.e-6))/(3-(1-1.e-6))
    # sigma sampled on each fast cell, lambda on a slower length.
    slow = 1+np.cos(2*np.pi*np.arange(60)/60)/3
    # Unit-speed outward excursion from inner radius on the final part of a path.
    t=(np.arange(1000)+.5)/1000
    outside=np.mean(np.maximum(t-.8,0)>0)
    return dict(n=n,m=m,d=d,ell0=ell0,runs=[solve(64,256,96),solve(96,512,144)],
                counter=dict(mean=slow.mean(),gap=max(abs(1-slow)),full=fraction,
                             lower=(1.5-1)/(3-1),outside=outside,hit=outside/.2))
