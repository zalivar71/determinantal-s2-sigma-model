from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def root(f,l,h):
    if not f(l)<=0<=f(h):
        raise ValueError('bracket')
    for _ in range(52):
        x=(l+h)/2
        if f(x)>0:
            h=x
        else:
            l=x
    return (l+h)/2

def bump(x):
    return 0. if abs(x)>=1 else m.exp(1-1/(1-x*x))

def grad(x):
    return -2*x*bump(x)/(1-x*x)**2

def slopes(n,c):
    return [c*grad((2*i+1)/n-1) for i in range(n)]

def avg(f):
    return 2*m.fsum(f)/len(f)

def shift(l,h):
    return avg([l*y*(1+y)/(1-l*y) for y in h])

def meter(obs,z):
    dt,w=obs
    return dt*m.fsum(y*y/(1-z*y) for y in w)

def single(d,obs):
    return root(lambda z:z*(1+z)*meter(obs,z)-d,0.,.99/max(obs[1]))

def both(A,B,F,G):
    def partner(u):
        return (A/meter(G,u)-u/2)/(u+.5)
    def residual(u):
        v=partner(u)
        if v<0:
            return B
        if v*max(F[1])>=1:
            return -B
        return B-A*meter(F,v)/meter(G,u)
    u=root(residual,0.,.99/max(G[1]))
    v=partner(u)
    return 2*u*v/(u+v),(u-v)/(u+v)

amps=(.053,.091,.069,.077)
l0=.82
def trial(n,drift):
    l=l0
    a=m.sqrt(l/(1+l))
    b=1/m.sqrt(1+l)
    waves=[slopes(n,c) for c in amps]
    q=[shift(l,h) for h in waves]
    null=budget=peak=0.
    for h,d in zip(waves,q):
        H=[]
        Q=[]
        for y in h:
            r=l*y*(1+y)/(1-l*y)
            peak=max(peak,abs(r))
            null=max(null,abs(-(1+r)**2+b*b*(1-r)**2+a*a*(1+r+2*y)**2))
            t=a*(1+y)
            x=a*y/b
            det=m.sqrt(1+x*x-t*t)
            H.append((1+x*x)/det-1/b)
            Q.append(t/det-a/b)
        budget=max(budget,abs(b*avg(H)-d),abs(b/a*avg(Q)-d))
    data=[]
    # Distinct readings of the same four paths. No interval from an overlap.
    for X,scale,start in ((28,1.4,-5),(0,.7,4),(-28,1.1,2)):
        base=[-9,3,-3,9]
        direction=[1,1,-1,-1]
        k=[1+u*drift for u in direction]
        order=sorted(range(4),key=lambda j:(base[j]-direction[j]*X)/k[j])
        ticks=[0.]*4
        empty=scale/a
        edge=-1e4
        for r,j in enumerate(order):
            extra=sum(q[i] for i in order[:r] if direction[i]!=direction[j])
            T=(base[j]+extra-direction[j]*X)/k[j]
            if T-1/k[j]<=edge:
                raise ValueError('overlap')
            edge=T+1/k[j]
            ticks[j]=start+scale*T/a
        def read(j):
            dtau=2*scale/(n*a*k[j])
            return dtau/empty,[empty*(a*(1+y*k[j])/scale)-1 for y in waves[j]]
        data.append(((ticks[1]-ticks[0])/empty,(ticks[3]-ticks[2])/empty,read(1),read(2)))
    R,M,L=data
    A=M[0]-R[0]
    B=M[1]-L[1]
    F,G=M[2:]
    x=single(A,G)
    y=single(B,F)
    est,v=both(A,B,F,G)
    return [null,budget,peak,max(abs(R[i]-L[i]) for i in (0,1)),A,B,x,y,est,v]

def fake(n):
    l=l0+.16
    err=clock=size=0.
    for c in amps:
        y=slopes(n,c)
        d=shift(l0,y)
        z=root(lambda w:shift(l,[w*t for t in y])-d,.4,1.2)
        err=max(err,abs(shift(l,[z*t for t in y])-d))
        size=max(size,abs(c-z*c))
        for i in range(81):
            t=(i-40)/40
            val=t+z*c*bump(t)
            local=root(lambda u:u+c*bump(u)-val,-1.,1.)
            err=max(err,abs(local+c*bump(local)-val))
            clock=max(clock,abs(t-local))
    return [err,clock,size,l]

def compute_data():
    return dict(still=trial(512,0.),drift=trial(512,.21),coarse=trial(128,.21),fake=fake(512))

replay_data = compute_data
