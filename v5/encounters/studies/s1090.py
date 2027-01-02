from pathlib import Path
from bisect import bisect_right
from itertools import product
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

a=.55
b=m.sqrt(1-a*a)

def physical(x,y):
    # direct conversion at fixed physical position, initial derivatives on two sides
    dx=m.hypot(b,x)
    dy=m.hypot(b,y)
    xp=(dx-a*x)/(2*(1+x*x))
    xm=(dy-a*y)/(2*(1+y*y))
    up=(a+dx*x)/(2*(1+x*x))
    um=(-a-dy*y)/(2*(1+y*y))
    return (up-um)-(xp-xm)*(up+um)/(xp+xm)

def slope(rate):
    return b*m.sinh(2*(m.atanh(rate)-m.atanh(a)))

def identities():
    err=[0.]*4
    for x,y in product((-6.,-.42,-.01,0.,.26,.71,2.),repeat=2):
        f=physical(x,y)
        r=physical(x,0.)
        s=physical(0.,y)
        d=m.hypot(b,x)+m.hypot(b,y)
        u=r-a
        v=s-a
        ans=((a*d+x+y)/(d+a*(x+y)),m.tanh(m.atanh(r)+m.atanh(s)-m.atanh(a)),
             a+(b*b*(u+v)-2*a*u*v)/(b*b+u*v))
        for i,k in enumerate(ans):
            err[i]=max(err[i],abs(f-k))
        err[3]=max(err[3],abs(slope(r)-x))
    return err

def ramp(x):
    if x<=0: return 0.
    if x>=1: return 1.
    return .5+.5*m.tanh(.5*(1/(1-x)-1/x))

def side(g,n):
    ends=[0.]
    slopes=[]
    work=0.
    for j in range(24*n):
        l=(j+.5)/n
        x=g*(ramp(l-2)*ramp(12-l)-ramp(l-13)*ramp(23-l))
        d=m.hypot(b,x)
        ends.append(ends[-1]+(1-a*x/d)/n)
        slopes.append(x)
        work+=(d-b)/n
    return ends,slopes+[0.],work

def travel(A,B):
    times=[0.]
    rates=[]
    phase=0.
    def at(w,k):
        return w[1][bisect_right(w[0],k)-1]
    ends=sorted(set(A[0]+B[0]))
    for k,l in zip(ends,ends[1:]):
        x=at(A,k)
        y=at(B,k)
        dt=(l-k)*sum((1+g*g)/(m.hypot(b,g)-a*g) for g in (x,y))/2
        times.append(times[-1]+dt)
        rates.append(physical(x,y))
        phase+=(rates[-1]-a)*dt
    return phase,[rates[bisect_right(times,t)-1] for t in (5.,6.,7.)]

def compare(n):
    r=.12
    x=slope(a+r)
    y=slope(a-r)
    A,B,O=side(x,n),side(y,n),side(0.,n)
    f,F=travel(A,B)
    g,G=travel(A,O)
    h,H=travel(O,B)
    _,Z=travel(A,side(-x,n))
    mark=2*a*r*r/(b*b-r*r)
    errs=[abs(f-g-h),max(abs(v-a-mark) for v in F),max(abs(u+v-2*a) for u,v in zip(G,H)),
          max(abs(v-a) for v in Z)]
    return [F[1]-a,-f/(a*(A[2]+B[2]))],errs

def checkjets():
    # singular frame for G in the tangent plane
    ratios=[0.,0.,0.]
    for x,y,z,t in product((.07,1.4,8.),(.04,.5,2.),(.25,.81,.97),(.1,1.2,2.4)):
        c=1+x*x
        e=1+y*y
        A=m.sqrt(c*e)
        k=m.sqrt(1-z*z)
        u,v=k*m.cos(t),k*m.sin(t)
        P,Q=m.cos(3*t),2*m.sin(2*t)
        h=m.sqrt(A*A+c*P*P+e*Q*Q)
        w=h-a*(u*P+v*Q)-b
        area=m.hypot((c*P/h-a*u)*y,(e*Q/h-a*v)*x)
        vals=(m.hypot(x,y)/(w/b+m.sqrt(2*w/b)),area/((1+a)*A),
              A*(m.hypot(b,a*z)-b)/w)
        ratios=[max(i,j) for i,j in zip(ratios,vals)]
    return ratios

def compute_data():
    m1,e=compare(32)
    m2,h=compare(64)
    return dict(local=identities(),plateau=m2,errors=h+[max(e),max(abs(v-w) for v,w in zip(m1,m2))],
                jets=checkjets())

replay_data = compute_data
