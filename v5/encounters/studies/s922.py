from pathlib import Path
import json
from math import exp,fsum,cos
from cmath import exp as cexp

p=Path(__file__).resolve().parents[1]
a,b=.8,.6
m,c=a/b,1/b
n=m*m
K=2*c*c-n
sig=1.5
u0,u1,u2,end=1.1,2.2,4.8,6.5
gap,width=.55,.4
r,s=n/(2*sig),n/(6*sig)
d3=(n+9*K)/(12*sig)

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def chi(x):
    y=x/width
    if abs(y)>=1:
        return 0.,0.,0.
    z=1-y*y
    f=exp(1-1/z)
    L=-2*y/(width*z*z)
    R=-(2/z**2+8*y*y/z**3)/width**2
    return f,f*L,f*(R+L*L)

def local(x,stage):
    # Differentiate the two unsimplified transfer integrands (5),(6).
    C,P,Px=chi(x)
    h=1.e-19
    C,P,Px=(1j*h*t for t in (C,P,Px))
    D=m*(1+P**2)+2*c*P
    B=c+m*P
    # The derivative at zero of the integral of P^2 vanishes.
    pre=2*m*c*C
    post=-pre
    if stage==1:
        g=(n-4*sig**2)*Px+B*(-m*(m*D+K)/(2*sig)+2*sig*D)
        return (cexp(-r*x-pre/(2*sig))*g).imag/h
    g=24*sig**2*Px-2*B*(-m*K/(2*sig)+2*sig*D)
    return (cexp(-s*x-pre/(4*sig)-post/(12*sig))*g).imag/h

def quad(fun):
    N=1024
    dx=2*width/N
    return dx*fsum(fun(-width+(i+.5)*dx) for i in range(N))

def one(stage):
    t=(r,s)[stage-1]
    direct=quad(lambda x:local(x,stage))
    transform=t*quad(lambda x:chi(x)[0]*exp(-t*x))
    return direct,transform

def pair(i,j):
    def term(stage,mid,sign):
        z=(r,s)[stage-1]
        return fsum(w*quad(lambda x:local(x,stage)*exp(-z*(mid+t-u0)))
                    for t,w in ((-gap,abs(sign)),(gap,sign)))
    return exp(-d3*(end-u0))*term(1,u1,i)*term(2,u2,j)/(8*sig*12*sig)

def kernel(x):
    t,y,d,w=1.,1.,-.25,-.25
    for j in range(1,16):
        t*=-x/(4*j*j)
        d*=-x/(4*j*(j+1))
        y+=t
        w+=d
    return y,w

def ramp(v):
    x=4*(v+.75)
    if x<=0:
        return 0.,0.
    if x>=1:
        return 1.,0.
    A,B=exp(-1/x),exp(-1/(1-x))
    return A/(A+B),4*A*B/(A+B)**2*(1/x**2+1/(1-x)**2)

def restore(N):
    g=[]
    for i in range(N+1):
        v=i/N-1
        z,dz=ramp(v)
        def k(j):
            t=j/N-1
            q=(n+K)*(u0+t)
            return q*kernel(q*(v-t))[1]
        rhs=exp(sig*v)*(dz+sig*z)-fsum(g[j]*k(j) for j in range(i))/N
        g.append(rhs/(1+k(i)/(2*N)))
    # Reconstruct the value from g by a separate quadrature.
    return fsum((1 if j in (0,N) else 4 if j%2 else 2)*w*
                kernel((n+K)*(u0+j/N-1)*(1-j/N))[0] for j,w in enumerate(g))/(3*N)

def jet(e,hz):
    ft,fz=.3*b*e,-.2*e
    wt,wz=a+.2*e**2,b*hz*e**2
    t=cos(.4*e)**2
    d=((1+fz*fz-ft*ft)*(1+t*(wz*wz-wt*wt))-t*(fz*wz-ft*wt)**2)**.5
    pf=((1+t*wz*wz)*ft-t*wz*fz*wt)/d
    q=t*((1+fz*fz)*wt-wz*fz*ft)/d
    S=-pf*fz-q*wz
    return S,S+m*wz

def compute_data():
    x,y=pair(1,-1),pair(-1,1)
    def edge(e):
        return [(i-j)/e**2 for i,j in zip(jet(e,.5),jet(e,-.5))]
    def square(t,j):
        return (chi(t+gap)[1]+j*chi(t-gap)[1])**2
    gram=max(abs(square(t/100,1)-square(t/100,-1)) for t in range(-100,101))
    return dict(first=list(one(1)),second=list(one(2)),
                order=[x,y,x-y,pair(0,-1),pair(1,0),gram],
                restore=[restore(i) for i in (32,64,128)],
                edge=[(4*j-i)/3 for j,i in zip(edge(.005),edge(.01))])

replay_data = compute_data
