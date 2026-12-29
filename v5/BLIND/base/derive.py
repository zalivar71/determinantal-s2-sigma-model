"""Generate results with no reference table or project imports, Python 3.10+."""
import cmath as c
from fractions import Fraction
import json
from math import pi, exp, sqrt, tanh


def step(fun, x, y, h):
    def inc(k, s):
        return tuple(v + s*d for v,d in zip(y,k))
    a=fun(x,y)
    b=fun(x+h/2,inc(a,h/2))
    w=fun(x+h/2,inc(b,h/2))
    d=fun(x+h,inc(w,h))
    return tuple(v+h*(i+2*j+2*k+l)/6 for v,i,j,k,l in zip(y,a,b,w,d))


def cell(n,terms):
    # Holomorphic pair on a square. Differentiate the series before quadrature.
    L=4*pi
    mass=0.
    fixed=0.
    for i in range(n):
        for j in range(n):
            z=pi*((i+.5)/n-.5+1j*((j+.5)/n-.5))
            a=ap=bp=0j
            b=1+0j
            for k in range(terms):
                m=2*k+1
                u=2*(-1)**k*exp(-pi*(k+.5)**2)
                v=2*(-1)**(k+1)*exp(-pi*(k+1)**2)
                a+=u*c.sin(m*z)
                ap+=m*u*c.cos(m*z)
                b+=v*c.cos((m+1)*z)
                bp-=(m+1)*v*c.sin((m+1)*z)
            A=sqrt(2)*b*b-a*a
            B=a*a
            At=2*(sqrt(2)*b*bp-a*ap)
            Bt=2*a*ap
            jx=(2*pi/L*abs(At*B-Bt*A)/(abs(A)**2+abs(B)**2))**2
            mass+=jx
            fixed+=jx/(1+jx)
    return dict(n=n,terms=terms,degree=mass*(L/n)**2/(4*pi),shear=fixed/n**2)


def envelope(n):
    m,p,b,ell=.85,.02,1.5,.02
    def h(x):
        y=(1-abs(x))/ell
        if y<=0: return 0.
        if y>=1: return 1/(2-ell)
        u=1/y-1/(1-y)
        return (0. if u>700 else 1/(1+exp(u)))/(2-ell)
    # Integrate directly in the complex field, including the gap.
    stages=[]
    for sgn in (1,-1):
        if sgn==-1: stages.append((2*b-2,0j,0j,0j))
        for lo,hi,count in [(-1,-1+ell,n),(-1+ell,1-ell,2*n),(1-ell,1,n)]:
            dx=(hi-lo)/count
            def q(x): return m*h(x)*c.exp(1j*sgn*p*x)
            for i in range(count):
                x=lo+i*dx
                stages.append((dx,q(x),q(x+dx/2),q(x+dx)))
    def a(eta):
        u,v=1+0j,0j
        def rhs(u,v,q): return q*v,-q.conjugate()*u-2*eta*v
        for dx,q0,q1,q2 in stages:
            if q0==q1==q2==0:
                v*=exp(-2*eta*dx)
                continue
            l,r=rhs(u,v,q0)
            s,t=rhs(u+dx*l/2,v+dx*r/2,q1)
            w,x=rhs(u+dx*s/2,v+dx*t/2,q1)
            y,z=rhs(u+dx*w,v+dx*x,q2)
            u+=dx*(l+2*s+2*w+y)/6
            v+=dx*(r+2*t+2*x+z)/6
        return u
    lo,hi=0.,.5
    if not a(lo).real<0<a(hi).real:raise ValueError("unbracketed")
    for _ in range(46):
        mid=(lo+hi)/2
        if a(mid).real>0:hi=mid
        else:lo=mid
    eta=(lo+hi)/2
    M=sum(dx*(abs(u)**2+4*abs(v)**2+abs(w)**2)/6 for dx,u,v,w in stages)
    return dict(n=n,eta=eta,residual=abs(a(eta)),M=M,wide=4*eta/M,
                narrow=4*eta*tanh(.8*eta)/M)


def radial(n):
    def obs(x,y):
        G,V,A,B=y
        D=1+G*G-V*V
        K=1+(G+x*V)**2-x*x
        H=(1+G**2)/sqrt(D)
        S=-G*V/sqrt(D)
        U=H-1-x*S
        if min(D,K,U,G,H-1)<=0:raise ValueError("invalid branch")
        return D,K,H,S,U
    def rhs(x,y):
        D,K,H,S,U=obs(x,y)
        d=2*y[0]*D/K
        return -x*d,d,(S+1)/(H-x*(S+1)),(S-1)/(H-x*(S-1))
    y=(8.,-8.,0.,0.)
    dx=1.8/n
    events=[]
    low,high=1.,1.
    label=.385
    for i in range(n):
        x=i*dx
        D,K,H,S,U=obs(x,y)
        scale=(64/U)**(1/3)
        low=min(low,scale*exp(-y[2]))
        high=max(high,scale*exp(-y[3]))
        state=step(rhs,x,y,dx)
        radius=label*scale
        after=label*(64/obs(x+dx,state)[4])**(1/3)
        if (radius-1)*(after-1)<=0:
            events.append(x+dx*(1-radius)/(after-radius))
        if y[1]<0<=state[1]:
            tau=x-dx*y[1]/(state[1]-y[1])
            peak=label*(64/obs(tau,step(rhs,x,y,tau-x))[4])**(1/3)
        y=state
    if len(events)!=2:raise ValueError("crossing count")
    return dict(n=n,crossings=events,turn_time=tau*peak,rmax=peak,
                sampled_foot_min=.36*low,sampled_foot_max=.41*high)


def run():
    return dict(square=[cell(n,terms) for n,terms in [(16,4),(32,5),(64,6)]],
                spectral=[envelope(n) for n in (32,64,128)],
                transport=[radial(n) for n in (900,1800,3600)],
                lower_bound=str(Fraction(41**3-36**3,64**3-19**3)))

if __name__=="__main__":
    print(json.dumps(run(),allow_nan=False,indent=2))
