from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
a=.4
b=m.sqrt(1-a*a)
c=.625
R=1.25

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def integrate(u,dx):
    return dx*(u[0]+u[-1]+4*u[1:-1:2].sum()+2*u[2:-1:2].sum())/3

def reading(A,y,blank=False):
    z=np.linspace(-2*R,2*R,1025)*m.copysign(1,A)
    X=(z-y)/2
    T=(z+y)/2
    f=np.tanh(X)
    g=1/np.cosh(X)
    if blank:
        f=np.ones_like(X)
        g=np.zeros_like(X)
    n=np.stack((f*np.cos(T),f*np.sin(T),g),axis=1)
    nt=np.stack((-n[:,1],n[:,0],np.zeros_like(X)),axis=1)
    nx=np.stack((g*g*np.cos(T),g*g*np.sin(T),-f*g),axis=1)
    dr=A*(nt+nx)/2
    ds=a*(nt-nx)/2
    C=m.sqrt(1-A*A)
    J,V=(C+b)/2,(C-b)/2
    Y=(dr-ds)/J
    vel=dr+ds-V*Y
    dot=lambda u,v:np.sum(u*v,axis=1)
    d=np.sqrt((1+dot(Y,Y))*(1-dot(vel,vel))+dot(Y,vel)**2)
    h=(1+dot(Y,Y))/d
    P=-dot(Y,vel)/d
    pi=h[:,None]*vel+P[:,None]*Y
    w=h-b-a*np.cross(n,pi)[:,2]
    F=P-a*np.cross(n,(P[:,None]*pi-Y)/h[:,None])[:,2]
    incoming=w*C-F
    expected=1-b*C-a*A*f*f
    return integrate(incoming,4*R/(1024*c))/2,max(abs(incoming-expected))

def paired():
    plus,er=reading(c,0)
    minus,em=reading(-c,0)
    xp,ep=reading(c,0,True)
    xm,en=reading(-c,0,True)
    return list(map(float,(plus-xp,minus-xm,2*a*m.tanh(R),xm-xp,
                            max(er,em,ep,en),abs(plus+minus-xp-xm),
                            abs(reading(c,25)[0]-xp))))

def ramps():
    x=np.arange(1024)/1024
    def step(v):
        w=np.zeros_like(v)
        w[v>=1]=1.
        i=(v>0)&(v<1)
        l=np.exp(-1/v[i])
        w[i]=l/(l+np.exp(-1/(1-v[i])))
        return w
    ramp=step(np.r_[x,1.])
    L=4*R/c
    half=c*integrate(ramp,1/1024)
    turn=integrate(c*(1-2*ramp),1/1024)
    size=2*L+3
    loss=a*(size+1)
    high=.8
    plateau=loss/(high-a)-1
    # a -> 0 (one), signed block (size), 0 -> a (one);
    # a -> high -> a, one unit per ramp.
    residuals=[]
    for sign in (1,-1):
        block=sign*(half+c*L+turn-c*L-half)
        delta=(integrate(-a*ramp,1/1024)+block-a*size+
               integrate(a*ramp-a,1/1024)+(high-a)*plateau+
               integrate((high-a)*ramp,1/1024)+integrate((high-a)*(1-ramp),1/1024))
        residuals.append(abs(delta))
    return list(map(float,(L,plateau,max(residuals),abs(turn),abs(c*L-4*R))))

def loss():
    # stationary transition, local z,y shifted by a common constant
    z=.7
    y=np.linspace(0,40,2049)
    f=1/np.cosh((z-y)/2)**2
    pot=integrate(2*f,40/2048)
    start=2*(1+m.tanh(z/2))
    t=1.e-5
    def g(z,y):
        return 1/m.cosh((z-y)/2)**2
    defect=max(abs((g(z,w+t)-g(z,w-t)+g(z+t,w)-g(z-t,w))/(2*t))
               for w in y[::64])
    moment=integrate(1+np.tanh((z-y)/2),40/2048)
    tail=2*m.log1p(m.exp(z-40))
    bound=2*m.log1p(m.exp(z))
    return list(map(float,(pot,abs(pot-2*start),defect,
                          abs(moment+tail-bound),max(y*(1+np.tanh((z-y)/2))),bound)))

def compute_data():
    return dict(paired=paired(),ramps=ramps(),loss=loss())

replay_data = compute_data
