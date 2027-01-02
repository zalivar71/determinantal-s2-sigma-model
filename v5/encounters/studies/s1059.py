from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def nodes(n,kind='set'):
    t,w=leggauss(n)
    v=1-t*t
    h=np.exp(1-1/v)
    u=-2*t/v**2
    jet=(h,h*u,h*(u*u-2/v**2-8*t*t/v**3))
    parts=[]
    def add(start,d,scale,count):
        for i in range(count):
            c=scale*(-1)**i*math.comb(count-1,i)**(1/3)
            parts.append((start+i*d+t,w,*(c*a for a in jet)))
    add(2,3,1,1 if kind=='one' else 5)
    if kind=='reverse':
        add(17,6,-.5,5)
    return tuple(np.concatenate(a) for a in zip(*parts))

def Q(r,W,t,x,tt,tx,xx):
    # t,x,tt,tx,xx are the derivatives of W in time and radius.
    a=t/r
    b=(x-W/r)/r
    return -r*(a*a*tt/r-2*a*b*(tx-a)/r+b*b*(xx-2*b)/r)

def first(data,R):
    x,w,h,a,e=data
    E=w @ (a*a)
    M=w @ h
    reduced=full=0.
    for y,m,g,b,s in zip(*data):
        r=R+(y-x)/2
        cross=Q(r,h+g,a+b,b-a,e+s,s-e,e+s)-Q(r,h,a,-a,e,-e,e)-Q(r,g,b,b,s,s,s)
        full+=m*(w @ cross)/4
        reduced-=m*w @ (g*(a*a/r**4-2*h*h/r**6)+h*(b*b/r**4-2*g*g/r**6))/2
    return -M*E,reduced,full

def tail(data,R,z,sigma):
    x,w,h,a,e=data
    p=R+sigma*(x-z)/2
    base=R+sigma*x
    v=0.
    for j,f in enumerate((-4*h*a*a-h*h*e,6*sigma*h*h*a,-2*h**3),3):
        v+=w @ (f*(p**(-j)-base**(-j)))/(2*sigma*j)
    b=w @ (-.5*h*a*a/p**4+h**3/(3*p**6))
    c=sigma*(w @ (-h*a*a/p**5+h**3/p**7))
    return v,b,c

def late(data,R,n):
    k,K,D=first(data,R)
    t,w=leggauss(n)
    q=R*(.55+.10*t[:,None])
    y=R*(.85+.20*t[None,:])
    r=R+(y-q)/2
    f,b,s=np.array([tail(data,R,z,-1) for z in y[0]]).T[:,None,:]
    g,a,e=np.array([tail(data,R,z,1) for z in q[:,0]]).T[:,:,None]
    W=K+f+g
    total=Q(r,W,a+b,b-a,e+s,s-e,e+s)
    static=Q(r,K,0.,0.,0.,0.,0.)
    def integrate(u):
        return w @ u @ w*.02*R**2/4
    def corners(x):
        return ((R*(1+(1.05-x)/2))**(-4)-(R*(1+(.65-x)/2))**(-4))
    predicted=K**3/10*(corners(.65)-corners(.45))
    # Separate refinement after the original checks.
    step=.1*R
    F,B,S=np.array([tail(data,R,z+step,-1) for z in y[0]]).T[:,None,:]
    G,A,E=np.array([tail(data,R,z+step,1) for z in q[:,0]]).T[:,:,None]
    shifted=Q(r,K+F+G,A+B,B-A,E+S,S-E,E+S)
    moment=data[1] @ (data[0]**4*data[2]*data[3]**2)
    diff=integrate(shifted)-integrate(total)
    approximation=0.
    for z,weight in zip((t+1)*step/2,w*step/2):
        def T(j):
            return 35*moment/32*((R+(y+z)/2)**(-j)+(R-(q+z)/2)**(-j))
        approximation+=weight*integrate(K**2/r**4*(18*T(10)+24*T(9)/r+6*T(8)/r**2))
    # Fixed observation points for extrema, separate from integration nodes.
    q=R*np.linspace(.45,.65,9)[:,None]
    y=R*np.linspace(.65,1.05,9)[None,:]
    r=R+(y-q)/2
    f,b,s=np.array([tail(data,R,z,-1) for z in y[0]]).T[:,None,:]
    g,a,e=np.array([tail(data,R,z,1) for z in q[:,0]]).T[:,:,None]
    W=K+f+g
    flux=-(a+b)*(b-a-W/r)
    m4=data[1] @ (data[0]**4*data[2]*data[3]**2)
    leading=-35*m4/32*((R+y/2)**(-8)+(R-q/2)**(-8))
    return np.array([K*R**4/k,D/K-1,np.max(abs((f+g)/K)),
                     integrate(total)/predicted,integrate(static)/predicted-1,
                     np.min(flux)*R**13,np.max(flux)*R**13,
                     np.max(abs((a+b)/leading-1)),np.max(abs((f+g)))*R**7, diff*R**19, diff/approximation])

def tune(data):
    x,w,h,a,_=data
    R,eps=80.,.25
    def charge(d):
        def side(s,c):
            r=R+s*x
            return w @ (r*c*a/np.sqrt(1+(eps*c)**2*((s*a-h/r)**2-a*a)/r**2))
        return side(-1,1.)+side(1,1.+d)
    lo,hi=-.1,.1
    for _ in range(50):
        c=(lo+hi)/2
        if charge(c)>0:
            lo=c
        else:
            hi=c
    return [float(charge(0)),c,float(charge(c))]

def compute_data():
    d={}
    for kind in ('set','reverse','one'):
        high,low=nodes(192,kind),nodes(144,kind)
        if kind=='set':
            d['tune']=tune(high)
        for R in (128,256,512):
            a=late(high,R,16)
            b=late(low,R,10)
            d[kind+str(R)]=a.tolist()+[float(max(abs(a-b)/(1+abs(a))))]
    return d

replay_data = compute_data
