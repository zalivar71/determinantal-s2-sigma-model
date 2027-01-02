from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def readings(points,R=1.):
    h=[m.fsum(u for y,u,_,_ in points if abs(y-x)<=R) for x,*_ in points]
    p=m.fsum(w*k for k,(_,w,_,_) in zip(h,points))
    q=m.fsum(w*k*k for k,(_,w,_,_) in zip(h,points))
    v=m.fsum(w*k*s for k,(_,w,s,_) in zip(h,points))/p
    return p,q,v,max(h)

def sample(n,t=0.,flip=1):
    core=[(x+.4*t,.3,.4,flip*z) for x,z in [(-.25,1),(.25,-1)]]
    return core+[(10*i-.5*t,.4/n,-.5,0) for i in range(1,n+1)]

def triple(n):
    def measure(groups):
        return [(10*i,x,0,0) for i,x in
                enumerate(groups+[(1-sum(groups))/n]*n)]
    p,q,*_=readings(measure([.6]))
    r,s,*_=readings(measure([.6/m.sqrt(2)]*2))
    return [abs(p-r),q-s,abs(q-.6**3)]

def discrepancy(n,flip):
    pts=sample(n,1.,flip)+[(x+.4,-w,v,z) for x,w,v,z in sample(n)]
    def norm(channel):
        return m.sqrt(max(0,m.fsum(
            w*u*m.exp(-.5*((x-y)/.3)**2)*channel(z,v)*channel(a,b)
            for x,w,v,z in pts for y,u,b,a in pts)))
    return [norm(lambda z,v:1),norm(lambda z,v:z),norm(lambda z,v:v)]

def phases(k):
    return max(abs(complex(m.cos(theta),m.sin(theta))-1)
               for theta in [.8*4*(m.hypot(k+i,j)-k-i)
                              for i,j in [(-1,1),(0,2),(2,1)]])

def compute_data():
    p,q,v,M=readings(sample(128))
    return dict(triples=triple(128),coarse=triple(32),
                motion=[q/p,M,m.sqrt(p),v,readings(sample(32))[2]],
                same=discrepancy(128,1),flip=discrepancy(128,-1),
                wave=[phases(k) for k in (64,128,256)])

replay_data = compute_data
