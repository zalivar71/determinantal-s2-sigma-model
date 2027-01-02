from pathlib import Path
import math as m
import json
import numpy as np
p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

a=.6
b=m.sqrt(1-a*a)
D=2.
nodes,weights=np.polynomial.legendre.leggauss(52)

def quad(lo,hi,splits):
    cuts=np.array(sorted(set([lo,hi]+[x for x in splits if lo<x<hi])))
    r=np.diff(cuts)[:,None]/2
    return (cuts[:-1,None]+r*(1+nodes)).ravel(),(r*weights).ravel()

def trial(H,eta,k):
    dh=H**-2
    knots=[.4,.9,D-dh,D,D+dh,3.1,3.6]
    def f(s):
        x=(np.minimum(s,4-s)-.4)/.5
        u=np.clip(x,1e-5,1-1e-5)
        step=1/(1+np.exp(np.clip(1/u-1/(1-u),-500,500)))
        val=np.where(x<=0,0,np.where(x>=1,1,step))
        grad=np.where((x>0)&(x<1),2*np.sign(D-s)*step*(1-step)*(u**-2+(1-u)**-2),0)
        t=(s-D)/dh
        w=np.maximum(1-t*t,1.e-6)
        g=np.exp(-t*t/w)
        return val+eta*t*g/H,grad+eta*H*g*(1-2*t*t/w**2)
    def wave(T,x):
        T,x=np.broadcast_arrays(T,x)
        left,right=-x-T,-x+T
        l,dl=f(left)
        r,dr=f(right)
        z=-k*k/4
        F=(l+r)/2
        Ft=(dr-dl)/2+T*z*(r+l)
        Fx=-(dr+dl)/2+T*z*(l-r)
        L=np.zeros_like(F)
        Lt=k*(r+l)/2
        Lx=k*(l-r)/2
        for low,high in zip(knots,knots[1:]):
            low=np.maximum(left,low)
            h=np.maximum(0,np.minimum(right,high)-low)/2
            s=low[:,None]+h[:,None]*(1+nodes)
            y=x[:,None]+s
            rho=T[:,None]**2-y*y
            A,B,C=np.zeros_like(s),np.zeros_like(s),np.zeros_like(s)
            for i in range(10,-1,-1):
                A=A*rho+z**i/m.factorial(i)**2
                B=B*rho+(i+1)*z**(i+1)/m.factorial(i+1)**2
                C=C*rho+(i+2)*(i+1)*z**(i+2)/m.factorial(i+2)**2
            w=f(s)[0]*h[:,None]*weights
            def integrate(t):
                return np.sum(w*t,axis=1)
            F+=T*integrate(B)
            Ft+=integrate(B)+2*T*T*integrate(C)
            Fx-=2*T*integrate(y*C)
            L+=k/2*integrate(A)
            Lt+=k*T*integrate(B)
            Lx-=k*integrate(y*B)
        return [np.stack((F,L),axis=1),np.stack((Ft,Lt),axis=1),np.stack((Fx,Lx),axis=1)]
    s,w=quad(0,4,knots)
    v,g=f(s)
    W=b/4*np.dot(w,g*g+2*k*k*v*v)
    P=k*k/2*np.dot(w,v*v)
    T,dt=quad(0,D,knots)
    I=np.dot(dt,f(T)[0])
    def dot(X,Y):
        return np.sum(X*Y,axis=1)/2
    F,Ft,Fx=wave(T,0.)
    Kt=np.dot(dt,dot(Ft,Ft)-dot(Fx,Fx)-k*k*dot(F,F))
    x,dx=quad(0,D,[abs(y-D) for y in knots])
    _,ut,ux=wave(D,x)
    _,vt,vx=wave(D,-x)
    Kx=np.dot(dx,dot(ut,vx)-dot(vt,ux))
    # For single wave flux the integration on the right extends to D+3.6.
    x,dx=quad(0,6,[abs(y-D) for y in knots]+[D+y for y in knots])
    _,ut,ux=wave(D,x)
    _,vt,vx=wave(D,-x)
    add=np.dot(dx,dot(vt,vx)-dot(ut,ux))
    def trace(l):
        u,ut,_=wave(D,np.array([l]))
        v,vt,_=wave(D,np.array([-l]))
        return (dot(ut,v)+dot(vt,u))[0]
    raw=Kt-a*a*trace(0.)
    quiet=Kt-0.*trace(0.)
    return dict(W=W,P=P,K=Kt,diff=abs(Kt-Kx),res=abs(Kt+k*k*I/8),
                slope=-eta*raw/H,off=abs(trace(.3)),speed=b*b*(add+Kx)/W,
                quiet=abs(quiet))

def compute_data():
    q=np.linspace(-5,5,121)[:,None]
    g=np.linspace(0,6,81)
    h=np.hypot(1,q)*np.hypot(1,g)
    gap=h-a*q-b-abs(b*q-a)*g
    s=1.
    t=abs(b*s-a)/(b+a*s)
    equality=abs(m.hypot(1,s)*m.hypot(1,t)-a*s-b-abs(b*s-a)*t)
    d=[trial(H,e,k) for H in (4,8,16) for e in (-1,1) for k in (.2,.1)]
    def low(key):
        return min(row[key] for row in d)
    def high(key):
        return max(row[key] for row in d)
    same=max(abs(d[i][key]-d[i+2][key]) for i in (0,1,4,5,8,9) for key in ('W','P'))
    def vals(*ys):
        return [float('%.11g'%v) for v in ys]
    return dict(price=vals(max(0.,-gap.min()),low('P'),equality,same,high('W')),
                balance=vals(high('diff'),-high('K'),low('speed'),
                             min(x['res']/y['res'] for x,y in zip(d[::2],d[1::2])),high('quiet')),
                edge=vals(high('off'),low('slope'),high('slope'),d[-1]['slope']*16,d[-3]['slope']*16))

replay_data = compute_data
