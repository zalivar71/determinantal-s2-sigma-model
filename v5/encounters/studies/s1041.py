from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
v=.45
c=1/m.sqrt(1-v*v)
A=(1+v)/2
B=1-A
wall=1.35

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(t,x):
    s=c*(x-v*t)
    f=1/m.cosh(s)
    g=m.tanh(s)
    z=np.exp(1j*(t+m.acos(v)))
    def vec(w,r):
        return np.array([w.real,w.imag,r])
    n=vec(z*(v+1j*g/c),f/c)
    nx=vec(z*1j*f*f,-f*g)
    nt=vec(z*(1j*v-g/c),0)-v*nx
    return n,nt+nx,nt-nx

def readings(t,x):
    n,q,r=jet(t,x)
    return ((1-np.cross(n,q)[2])/2,(1-np.cross(n,r)[2])/2,-np.cross(r,q)[2]/2)

def test_profile():
    err=0.
    dt=1.e-5
    for i in range(-20,21):
        t=i/11
        x=i/7+v*t
        n,q,r=jet(t,x)
        left,right,source=readings(t,x)
        slope=(readings(t+dt,x-dt)[0]-readings(t-dt,x+dt)[0])/(2*dt)
        err=max(err,abs(q @ q-1),abs(r @ r-1),abs(slope-source),
                abs(left+right-1/m.cosh(c*(x-v*t))**2),abs(right-left-v*(left+right)))
    tau=1.8
    dt=tau/512
    g=sum((1 if j in (0,512) else 2 if j%2==0 else 4)*
          readings(-j*dt,wall+j*dt)[2] for j in range(513))*dt/3
    inc,out,_=readings(0,wall)
    before=readings(-tau,wall+tau)[0]
    return [float(i) for i in (err,inc,out,before,g,abs(inc-before-g))]

def solve(h,N,amplitude):
    k=A*h/(2*B)
    du=h/N
    dl=k/N
    d=wall+A*h/4
    def theta(u):
        return 2*m.atan(m.exp(c*(d-A*u)))
    def ode(u,y):
        z=8*(u/h-.5)
        bump=m.exp(1-1/(1-z*z)) if abs(z)<1 else 0
        angle=2*(theta(u)+amplitude*bump*(theta(0)-theta(u)))
        n,q=y[:3],y[3:]
        r=m.cos(angle)*q-m.sin(angle)*np.cross(n,q)
        return .5*np.r_[r,-(q @ r)*n]
    n,q,_=jet(0,d)
    state=np.r_[n,q]
    row=np.empty((N+1,3))
    row[0]=n
    for i in range(N):
        u=i*du
        f=du*ode(u,state)
        g=du*ode(u+du/2,state+f/2)
        r=du*ode(u+du/2,state+g/2)
        s=du*ode(u+du,state+r)
        state=state+(f+2*g+2*r+s)/6
        row[i+1]=state[:3]
    for j in range(1,N+1):
        nextrow=np.empty_like(row)
        nextrow[0]=jet(j*dl/2,d+j*dl/2)[0]
        for i in range(N):
            axis=row[i+1]+nextrow[i]
            nextrow[i+1]=axis*(2*(axis @ row[i])/(axis @ axis))-row[i]
        if j==N-1:
            prev2=row
        prev,row=row,nextrow
    q=(3*row-4*prev+prev2)/dl
    r=2*np.gradient(row,du,axis=0,edge_order=2)
    incoming=(1-np.cross(row,q)[:,2])/2
    source=-np.cross(r,q)[:,2]/2
    parts=(source[1:]+source[:-1])*du/4
    mid=3*N//4
    return np.array([incoming[-1],sum(parts[:mid]),sum(parts[mid:]),
                     incoming[0],np.max(np.abs(np.sum(row**2,axis=1)-1)),
                     incoming[3*N//8]])

def tile(h,N):
    x=solve(h,N,0)
    y=solve(h,N,1)
    inc,outer,inner,origin,_,_=x-y
    exact=readings((h+A*h/(2*B))/2,wall-A*h/4+v*(h+A*h/(2*B))/2)[0]
    return [N,h]+[float(t) for t in (inc,outer,inner,abs(inc-outer-inner),abs(origin),
                                     max(x[4],y[4]),abs(x[0]-exact))]

def transit():
    a=.6
    b=m.sqrt(1-a*a)
    err=0.
    peak=0.
    for i in range(-24,25):
        s=i/100
        u=a-b*s
        D=m.sqrt(1+s*s-u*u)
        H=(1+s*s)/D
        pi=u/D
        P=-pi*s
        J=(P*pi-s)/H
        w=H-a*pi-b
        flux=P-a*J
        err=max(err,abs(w-s*s/(b+a*s)),abs((w-flux/b)/2))
        peak=max(peak,w)
    return [peak,err]

def compute_data():
    return dict(profile=test_profile(),transit=transit(),
                cells=[tile(h,N) for h in (.18,.09) for N in (96,192)],
                zero=[float(abs(solve(.18,96,0)[5]-solve(.18,96,1)[5]))])

replay_data = compute_data
