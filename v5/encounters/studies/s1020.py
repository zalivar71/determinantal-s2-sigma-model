from pathlib import Path
import json
from math import sin,cos,tan,pi,exp,sqrt,tanh,fsum,log,cosh
from random import Random

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def simp(f,n=384):
    return fsum((1 if j in (0,n) else 2 if j%2==0 else 4)*f(2*j/n-1) for j in range(n+1))*2/(3*n)
def volume(f):
    return pi*simp(lambda x:(1-x*x)*f(x))
def face(f):
    return 2*pi*simp(lambda x:x*f(x),512)

def boundary(gamma):
    a0=-.22
    a1=.46
    def p1(x):
        return tan(gamma*x)
    def h(x,a):
        return (1+p1(x)**2)/sqrt(1+p1(x)**2-a*a)
    def read(a):
        return volume(lambda x:h(x,a)),volume(lambda x:a/sqrt(1+p1(x)**2-a*a))
    moments=[0.]
    err=0.
    for j in range(19):
        b=face(lambda x:sin(gamma*x)*cos(gamma*x)**(2*j))
        m=(b+2*j*gamma*moments[-1])/((2*j+1)*gamma)
        err=max(err,abs(m-volume(lambda x:cos(gamma*x)**(2*j+1))))
        moments.append(m)
    def H_Q(a):
        H=Q=0.
        c=1.
        for j in range(19):
            H+=c*moments[j]
            Q+=a*c*moments[j+1]
            c*=a*a*(2*j+1)/(2*j+2)
        return H,Q
    moments[0]=read(a0)[0]-H_Q(a0)[0]
    past=read(-a1)
    H,Q=read(a1)
    bH,bQ=H_Q(a1)
    step=1e-5
    flux=face(lambda x:p1(x)/sqrt(1+p1(x)**2-a1*a1))
    plus,minus=[read(a1+delta) for delta in (step,-step)]
    bal=max(abs((a1 if i==0 else 1)*flux-(plus[i]-minus[i])/(2*step)*gamma*(1-a1*a1)) for i in range(2))
    t=.37
    x=.24
    f=lambda t,x: log(cosh(gamma*t)/cos(gamma*x))/gamma
    d=.001
    tt=(f(t+d,x)+f(t-d,x)-2*f(t,x))/d**2
    xx=(f(t,x+d)+f(t,x-d)-2*f(t,x))/d**2
    residual=(1+p1(x)**2)*tt-(1-tanh(gamma*t)**2)*xx
    return [err,abs(H-bH),abs(Q-bQ),bal,abs(H-past[0])+abs(Q+past[1]),abs(residual),flux]

def deriv(x):
    if abs(x)>=1:
        return 0.
    return -2*x*exp(1-1/(1-x*x))/(1-x*x)**2

def pair(eps):
    g=.6
    a=.28
    def row(j):
        s=(j+.5)/128
        fp=deriv((s-.25)/.15)/.15
        l=.2*deriv((s-.625)/.125)/s**2
        return s,fp,l
    def compare(lam):
        energy=charge=rate=0.
        for j in range(128):
            s,fp,l=row(j)
            charge+=eps*l*s*s
            if fp==0. and l==0.:
                continue
            for i in range(24):
                z=(i+.5)/24
                p0=tan(g*s*z)
                q0=a/sqrt(1+p0*p0-a*a)
                p2=p0*p0+2*p0*lam*fp*z+(lam*fp)**2
                q=q0+eps*l
                energy+=s*s*(sqrt((1+p2)*(1+q*q))-sqrt((1+p0*p0)*(1+q0*q0)))
                rate=max(rate,abs(q*sqrt((1+p2)/(1+q*q))-a))
        return energy*4*pi/(128*24),abs(charge)*4*pi/128,rate
    bias=compare(0.)[0]
    lo,hi=0.,.0004
    for _ in range(38):
        mid=(lo+hi)/2
        if compare(mid)[0]>0: lo=mid
        else: hi=mid
    delta,ch,v=compare(mid)
    return [bias,mid,abs(delta),ch,v]

def jet():
    rng=Random(1020)
    def rand():
        return rng.uniform(-5,5)
    def dot(u,v):
        return sum(x*y for x,y in zip(u,v,strict=True))
    def norm(u):
        return sqrt(dot(u,u))
    best=0.
    for _ in range(256):
        x=[0,1,0]+[rand() for j in range(3)]
        y=[-1,0,0]+[rand() for j in range(3)]
        v,w=rand(),rand()
        b=[rand()/10 for j in range(6)]
        A,B,C=dot(x,x),dot(x,y),dot(y,y)
        h=sqrt(A*C-B*B+A*v*v+2*B*v*w+C*w*w)
        r=(A*v+B*w)/h-dot(x,b)
        s=(B*v+C*w)/h-dot(y,b)
        actual=sqrt((C*r*r-2*B*r*s+A*s*s)/(A*C-B*B))
        lower=norm([(v*i+w*j)/h-t/2 for i,j,t in zip(x,y,b,strict=True)])-norm(b)/2
        best=max(best,lower/actual)
    a=.23
    c=.68
    q=c/sqrt(1-c*c)
    return [best,abs(abs(q/sqrt(1+q*q)-a/2)-a/2-(c-a))]

def compute_data():
    return dict(boundary=[boundary(g) for g in (.3,-.6)],pair=[pair(s) for s in (.002,.001,.0005)],jet=jet())

replay_data = compute_data
