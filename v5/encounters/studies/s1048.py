from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
tau,lam=.75,.95
l,h=2.,.5

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def primitive(t,n):
    return 2*(1-(1+max(t,0)/2)**(1-n))/(n-1)

def H(t):
    return primitive(t,8)-primitive(t-2,8)-.5*(primitive(t,4)-primitive(t-2,4))**2

def diff(t):
    g=(1+t/2)**-4
    return g*(g-primitive(t,4))

def maximum():
    lo,hi=0.,1.
    for _ in range(60):
        x=(lo+hi)/2
        if diff(x)>0:
            lo=x
        else:
            hi=x
    dt=.00001
    return [x,H(x),abs(H(x+dt)-H(x-dt))/(2*dt),H(tau)-H(lam),H(5.)]

def bump(q):
    d=1-q*q
    f=np.exp(1-1/d)
    a=-2*q/d**2
    return f,a*f,(a*a-2/d**2-8*q*q/d**3)*f

def data(n,R):
    nodes,weights=leggauss(n)
    f,g,_=bump(nodes)
    I=weights @ (f*g*g)
    def tail(y):
        if y<=-1:
            return 0.,0.
        half=(min(y,1)+1)/2
        q=-1+half*(nodes+1)
        w=half*weights
        f,g,b=bump(q)
        x=R+(q+y)/2
        base=R+q
        val=acc=0.
        for j,c in [(4,-4*f*g*g-f*f*b),(5,6*f*f*g),(6,-2*f**3)]:
            val+=w @ (c/x**j)
            acc+=w @ (2*c*(base**(1-j)-x**(1-j))/(j-1))
        return .5*R**4/I*val,.5*R**3/I*acc
    def integrate(low,high,cuts,fun):
        grid=[low]+sorted(set(z for z in cuts if low<z<high))+[high]
        result=0.
        for a,b in zip(grid,grid[1:]):
            for x,w in zip(nodes,weights):
                result+=w*(b-a)/2*fun((a+b+(b-a)*x)/2)
        return result
    def read(t,B):
        a=t-R
        def direct(r):
            u,v=tail(a+r)
            j,k=tail(a-r)
            return .5*((u-j)**2+(u+j-(v-k)*R/r)**2)/R
        E=integrate(0,B,[abs(a+1),abs(a-1)],direct)
        def pair(y):
            d=tail(y)[0]
            return np.array([d*d,d])/R
        m,z=integrate(a-B,a+B,[-1.,1.],pair)
        return float(E),float(abs(E-(m-.5*R/B*z*z)))
    values=[read(5.,R+l+h),read(tau*R,R+l),read(lam*R,R+l+h),
            read(2.4*R,R+l),read(5*R,R+l+h)]
    return [x[0] for x in values]+[max(x[1] for x in values)]

def reserve(n):
    def rhs(x,P):
        return -2*diff(x)/(P+math.sqrt(P*P-4*diff(x)))
    x=.3
    P=2.
    dt=.005/n
    vals=[]
    for i in range(140*n+1):
        vals.append(P)
        a=rhs(x,P)
        b=rhs(x+dt/2,P+dt*a/2)
        c=rhs(x+dt/2,P+dt*b/2)
        d=rhs(x+dt,P+dt*c)
        P+=dt*(a+2*b+2*c+d)/6
        x=.3+(i+1)*dt
    vals=np.array(vals)
    j=np.arange(20*n,136*n+1)
    D=(vals[j-2]-8*vals[j-1]+8*vals[j+1]-vals[j+2])/(12*dt)
    power=D*(D+vals[j])
    err=max(abs(power[i]+diff(.3+idx*dt)) for i,idx in enumerate(j))
    y=power[70*n:110*n+1]
    total=dt/3*(y[0]+y[-1]+4*sum(y[1:-1:2])+2*sum(y[2:-1:2]))
    return [float(min(power)),float(max(power)),float(err),
            float(abs(total-H(tau)+H(lam))),float(vals[90*n]**2/2)]

def compute_data():
    lo,hi=[data(n,4096) for n in (80,112)]
    other=data(112,128)
    need=[0.,H(tau),H(lam),H(2.4),H(5.)]
    return dict(shape=maximum(),small=other,large=hi,
                control=[max(abs(a-b) for a,b in zip(lo,hi)),
                         max(abs(a-b) for a,b in zip(hi,need)),
                         hi[1]-hi[0]-hi[2],hi[1]-hi[0]-hi[4]],
                reserve=reserve(2))

replay_data = compute_data
