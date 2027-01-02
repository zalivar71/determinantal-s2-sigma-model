from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def shape(x,j):
    if abs(x)>=1:
        return 0.,0.
    w=1-x*x
    v=(.37 if j else .42)*m.exp(1-1/w)
    k=.24 if j else 0
    return v*(1+k*x),v*(k-2*x*(1+k*x)/w**2)

n=1024
dx=2/n
samples=[[shape(-1+dx*(i+.5),j)[1] for i in range(n)] for j in (0,1)]

def delay(j,z,l):
    return dx*z*(1+z*l*l)*m.fsum(u*u/(1-z*l*u) for u in samples[j])

def prefix(j,z,l):
    vals=[0.]
    for u in samples[j]:
        vals.append(vals[-1]+dx*z*u*(l+u)/(1-z*l*u))
    def eval_at(x):
        if x<=-1:
            return 0.
        if x>=1:
            return vals[-1]
        a=(x+1)/dx
        i=min(n-1,int(a))
        return vals[i]+(a-i)*(vals[i+1]-vals[i])
    return eval_at

def field(z,l):
    f,g=[prefix(j,z,l) for j in (0,1)]
    def at(t,y):
        u,v=t+y,t-y
        for _ in range(10):
            u,v=t+y-g(v),t-y-f(u+5)-f(u-5)
        return l*t+shape(u+5,0)[0]+shape(u-5,0)[0]+shape(v,1)[0]
    return at

def compute_data():
    z,l=.08,.17
    f=field(z,l)
    def mark(y,i):
        times=[5*i-y+k/128 for k in range(-175,176)]
        weights=[(f(t,y)-l*t)**2 for t in times]
        return m.fsum(t*w for t,w in zip(times,weights))/m.fsum(weights)
    def gap(y):
        return mark(y,1)-mark(y,-1)
    shift=gap(0)-gap(10)
    lo,hi=0.,.16
    for _ in range(50):
        mid=(lo+hi)/2
        if delay(1,mid,l)<shift:
            lo=mid
        else:
            hi=mid
    def rate(x):
        return l*m.sqrt(x/(1+x*l*l))
    errors=[abs(prefix(j,z,l)(2)-delay(j,z,l)) for j in (0,1)]
    errors.extend([abs(shift-delay(1,z,l)),abs(rate(mid)/rate(z)-1)])
    def sep(z,l,j):
        z2,l2=(z/2,l) if j==0 else (z,l/2)
        a,b=field(z,l),field(z2,l2)
        return max(abs(a(t,y)-b(t,y)) for t in range(-12,13)
                   for y in range(-9,10))
    ratios=[sep(.002,.1,0)/sep(.001,.1,0),sep(.08,.002,1)/sep(.08,.001,1)]
    def score(r,j):
        z,l,H=[(r*r,1,1),(r**(2/3),r**(2/3),1),(.08,r/m.sqrt(.08),1),
               (.08,r/m.sqrt(.08),1/r)][j]
        return min(delay(1,z,l),l*H)
    scaling=[score(8e-6,j)/score(1e-6,j) for j in range(4)]
    return dict(errors=errors,ratios=ratios,scaling=scaling)

replay_data = compute_data
