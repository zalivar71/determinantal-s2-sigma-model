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

from bisect import bisect_right

amps=(.053,.091,.069,.077)
asym=(.21,-.35,.44,-.28)
direction=(1,1,-1,-1)
base=(-9,3,-3,9)
lam=.82
gap=.23
window=2.25

def wave(j,x):
    return amps[j]*bump(x)*(1+asym[j]*x)

def slope(j,x):
    if abs(x)>=1:
        return 0.
    return amps[j]*bump(x)*(asym[j]-2*x*(1+asym[j]*x)/(1-x*x)**2)

def forward(n,beta):
    # Lab edges without any local ticks.
    def delay(j):
        total=[]
        for i in range(n):
            y=slope(j,(2*i+1)/n-1)
            w=lam*y*(1+y)/(1-lam*y)
            if abs(w)>=1 or 1-lam*y<=0:
                raise ValueError('graph')
            total.append(w)
        return 2*m.fsum(total)/n
    q=[delay(j) for j in range(4)]
    ks=[1+u*beta for u in direction]
    pairs=[]
    for X in (28,0,-28):
        order=sorted(range(4),key=lambda j:(base[j]-direction[j]*X)/ks[j])
        edge=[0.]*4
        last=-1e4
        centers={}
        for i,j in enumerate(order):
            prev=sum(q[t] for t in order[:i] if direction[t]!=direction[j])
            center=(base[j]+prev-direction[j]*X)/ks[j]
            centers[j]=center
            edge[j]=center-1/ks[j]
            if edge[j]<=last:
                raise ValueError('overlap')
            last=center+1/ks[j]
        if X==0:
            for j in (1,2):
                for i in range(4):
                    if i!=j and abs(centers[i]-centers[j])<=window+(1+gap)/ks[i]:
                        raise ValueError('reading extent')
        pairs.append((edge[1]-edge[0],edge[3]-edge[2]))
    r,x,l=pairs
    return {1:x[1]-l[1],-1:x[0]-r[0]}

def record(n,beta,j):
    k=1+direction[j]*beta
    a=m.sqrt(lam/(1+lam))
    b=1/m.sqrt(1+lam)
    # Samples at uniform ticks in a freely distorted local clock.
    time=[]
    theta=[[],[],[]]
    signal=[]
    for i in range(n+1):
        tick=(2*i/n-1)*window
        t=tick+.12*bump(tick/1.6)
        time.append(t)
        x=k*t
        for chan,w in zip(theta,(-gap,0,gap)):
            chan.append(t+wave(j,x+w))
        y=slope(j,x)
        th_t=a*(1+y)
        th_x=a*direction[j]*y/b
        det=m.sqrt(1+th_x**2-th_t**2)
        q=th_t/det
        flux=-th_x/det
        if j==2:
            q-=beta*b*flux
        signal.append((q-a/b)*(.61 if j==1 else 1.37))
    return theta,signal,time

def measure(Y,p):
    samples=[(b-a,(u+v)/2) for a,b,u,v in zip(Y,Y[1:],p,p[1:])]
    if min(d for d,_ in samples)<=0:
        raise ValueError('phase')
    t=root(lambda t:-m.fsum(d*v/(1+t*v) for d,v in samples),0.,-.99/min(p))
    z=[(d,t*v) for d,v in samples]
    return z,m.fsum(d*v*v/(1+v) for d,v in z)

def current(B,records):
    Z={}
    L={}
    for j,(Y,p) in records.items():
        Z[j],K=measure(Y,p)
        L[j]=B[j]/K
    P=m.sqrt(L[1]*L[-1])
    D=(m.sqrt(L[1])-m.sqrt(L[-1]))/(m.sqrt(L[1])+m.sqrt(L[-1]))
    u=D*(1-P)/P
    s=P*(1-u*u)
    times={}
    for j,z in Z.items():
        row=[records[j][0][0]]
        for d,v in z:
            row.append(row[-1]+d*(1+P*(1-j*u)*v)/(1+v))
        times[j]=row
    return s,u/(1-s),times

def centroid(x,y):
    tot=wt=0.
    for a,b,c,d in zip(x,x[1:],y,y[1:]):
        w=(b-a)*(abs(c-a)+abs(d-b))/2
        tot+=w
        wt+=w*(a+b)/2
    return wt/tot

def triple(rows):
    x,y,z=rows
    step=centroid(x,y)-centroid(y,z)
    if step<=0:
        raise ValueError('step')
    def time(u):
        j=0
        while u<x[-1]:
            i=bisect_right(x,u)-1
            u=y[i]+(u-x[i])*(y[i+1]-y[i])/(x[i+1]-x[i])+step
            j+=1
            if j>256:
                raise ValueError('iteration')
        return u-j*step
    return step,[time(u) for u in x]

def by_angle(B,theta):
    steps={}
    times={}
    for j,rows in theta.items():
        steps[j],times[j]=triple(rows)
    drift=(steps[-1]-steps[1])/(steps[-1]+steps[1])
    rates=[]
    for j,T in times.items():
        k=1+j*drift
        H=[u-t for u,t in zip(theta[j][1],T)]
        pairs=[(b-a,((y-x)/(b-a))/k) for a,b,x,y in zip(T,T[1:],H,H[1:])]
        def residual(l):
            return l*(1+l)*k*m.fsum(dt*v*v/(1-l*v) for dt,v in pairs)-B[j]*(2-k)
        z=root(residual,0.,.99/max(v for _,v in pairs))
        rates.append(z/(1+z))
    return steps,times,drift,rates

def trial(n,beta):
    B=forward(n,beta)
    sig={}
    obs={}
    T={}
    for j in (1,2):
        sign=direction[j]
        obs[sign],p,T[sign]=record(n,beta,j)
        sig[sign]=(obs[sign][1],p)
    s,v,t1=current(B,sig)
    steps,t2,w,rates=by_angle(B,obs)
    def err(X,Y):
        return max(abs(a-b) for j in X for a,b in zip(X[j],Y[j]))
    tick={j:[(2*i/n-1)*window for i in range(n+1)] for j in T}
    step_err=max(abs(steps[j]-gap/(1+j*beta)) for j in steps)
    return [s,v,err(t1,T),step_err,w,*rates,err(t2,T),err(t1,t2),err(tick,T)]

def fake(n):
    s=lam/(1+lam)
    w=s+.08
    err=clock=cost=gain=0.
    for j in range(4):
        h=[slope(j,(2*i+1)/n-1) for i in range(n)]
        def delay(a,c):
            # direct D' integrated in the phase parameter
            l=a/(1-a)
            total=[]
            for x in h:
                y=c*x/(1-c*x)
                total.append((1-c*x)*l*y*(1+y)/(1-l*y))
            return 2*m.fsum(total)/n
        d=delay(s,1.)
        c=root(lambda t:delay(w,t)-d,.2,1.3)
        cost=max(cost,abs(delay(w,c)-d))
        gains=[]
        for i,x in enumerate(h):
            R=x/(1-s-x)
            R2=c*x/(1-w-c*x)
            g=(1-w-c*x)/(1-s-x)/c
            err=max(err,abs(g*R2-R))
            gains.append(g)
            clock=max(clock,abs((1-c)*wave(j,(2*i+1)/n-1)))
        gain=max(gain,max(gains)-min(gains))
    return [cost,err,clock,gain,s,w]

def compute_data():
    return dict(still=trial(4096,0.),coarse=trial(1024,.18),drift=trial(4096,.18),fake=fake(512))

replay_data = compute_data
