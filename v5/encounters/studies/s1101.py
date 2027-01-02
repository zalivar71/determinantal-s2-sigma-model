from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def state(a,f,g):
    b=m.sqrt(1-a*a)
    A=f*f/(b+a*f)
    B=g*g/(b-a*g)
    r=(A-a*f)/b
    l=(B+a*g)/b
    xa,xb=(1-r)/2,(1-l)/2
    ta,tb=-(1+r)/(2*b),(1+l)/(2*b)
    det=xa*tb-xb*ta
    xgrad=(f*tb-g*ta)/det
    speed=a+(xa*g-xb*f)/det
    d=np.sqrt(1+xgrad*xgrad-speed*speed)
    H=(1+xgrad*xgrad)/d
    w=H-a*speed/d-b
    F=-(speed-a)*xgrad/d
    err=max(np.max(abs(w*xa-F*ta-A)),np.max(abs(w*xb-F*tb-B)),
            np.max(abs(H-(1+r)*(1+l)/(b*(1-r*l)))))
    return w,F,err

def layer(x0,width,target,sign,a,N):
    b=m.sqrt(1-a*a)
    x=np.linspace(0,width,N+1)
    def step(z):
        u=np.clip(z/.018,-.999,.999)
        return (1+np.tanh(2*u/(1-u*u)))/2
    def integ(f):
        return np.r_[0,np.cumsum(f[1:]+f[:-1])]*(width/(2*N))
    def profile(h):
        c=a*(1+h)/(2*b)
        plus,minus=c+m.sqrt(c*c+h),c-m.sqrt(c*c+h)
        mid=.018-.964*minus/(plus-minus)
        z=x/width
        f=plus*step(z-.018)+(minus-plus)*step(z-mid)-minus*step(z-.982)
        r=(b*f*f-a*f)/(b+a*f)
        return sign*f,r,integ(r)
    low,high=0.,2*target/width
    for _ in range(43):
        h=(low+high)/2
        f,r,R=profile(h)
        if R[-1]>target: high=h
        else: low=h
    err=max(abs(integ(f)[-1]),abs(R[-1]-target),
            abs(integ(f*f/(b+sign*a*f))[-1]-target*b))
    if sign>0: R=R[-1]-R
    return x+x0,f,r,R,err

def test(N,a):
    b=m.sqrt(1-a*a)
    x,f,r,R,e=layer(0,4,1,1,a,N)
    y,g,l,L,d=layer(28,4,9,-1,a,N)
    def crossing(pos,T):
        t=T*(np.arange(2*N)+.5)/(2*N)
        low=pos-b*t-4
        high=pos-b*t+15
        for _ in range(42):
            u=(low+high)/2
            v=pos+b*t-np.interp(u,x,R)
            right=u-np.interp(v,y,L)>pos-b*t
            low=np.where(right,low,u)
            high=np.where(right,u,high)
        w,F,err=state(a,np.interp(u,x,f),np.interp(v,y,g))
        return np.mean(F)*T,err
    t1,t2=29/(2*b),37/(2*b)
    I,h=crossing(14.25,t1)
    J,j=crossing(13.75,t2)
    # x along each label on the two slices, extremal labels read independently.
    def edges(t):
        # beta+L(beta)=2bt+alpha-R(alpha).
        v=np.interp(2*b*t+x-R,y+L,y)
        p=x+b*t-np.interp(v,y,L)
        u=np.interp(y+L-2*b*t,x-R,x)
        q=y-b*t+np.interp(u,x,R)
        return min(p.min(),q.min()),max(p.max(),q.max())
    left=edges(t1)[0]
    right=edges(t2)[1]
    return [max(e,d,h,j),1-r.max()*l.max(),left-14.25,13.75-right,
            abs(I-b)+abs(J+9*b),I-J-9*b]

def wide():
    a=.6
    x,f,r,R,e=layer(0,20,1,1,a,2048)
    y,g,l,L,d=layer(120,20,9,-1,a,2048)
    return [max(e,d),1-r.max(),1-l.max()]

def edge():
    data=[]
    for s in (3.4,3.04,3.004):
        r,l=1/s,9/s
        data.extend([s-3,(1+r)*(1+l)/(.8*(1-r*l))])
    return data

def compute_data():
    data=dict(rest=test(4096,0),spin=test(4096,.6),coarse=test(1024,.6),
              wide=wide(),edge=edge())
    return {k:[round(float(y),9) for y in x] for k,x in data.items()}

replay_data = compute_data
