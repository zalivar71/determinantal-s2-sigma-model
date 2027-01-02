from pathlib import Path
import math as m
from itertools import combinations
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def profiles():
    n=8
    states=list(combinations(range(n),4))
    count=bad=0
    sizes={}
    for S in states:
        allowed=set()
        def visit(i,t):
            if i==len(S):
                allowed.add(tuple(sorted(t)))
                return
            visit(i+1,t|{S[i]})
            for j in range(S[i]+1,n):
                if j not in S and j not in t:
                    visit(i+1,t|{j})
        visit(0,set())
        sizes[S]=len(allowed)
        for v in states:
            criterion=all(sum(x<=j for x in v)<=sum(x<=j for x in S) for j in range(n))
            bad+=int(criterion!=(v in allowed))
            count+=int(criterion)
    late=list(states)
    left=[v for v in late if set(v)>={0,1,2}]
    right=[v for v in late if set(v)>={4,5,6}]
    return [bad,count,sizes[(0,1,2,3)],sizes[(0,2,4,6)],len(left),len(right),len(set(left)&set(right))]

a=.6
b=m.sqrt(1-a*a)
def ea(f):
    return f*f/(b+a*f)
def eb(g):
    return g*g/(b-a*g)
def jets():
    err=0.
    gap=1.
    for i in range(-16,17):
        for j in range(-16,17):
            f,g=i/32,j/70
            r,l=(ea(f)-a*f)/b,(eb(g)+a*g)/b
            gap=min(gap,1-r*l)
            ta,tb=-(1+r)/(2*b),(1+l)/(2*b)
            xa,xb=(1-r)/2,(1-l)/2
            det=ta*xb-tb*xa
            Y=(ta*g-tb*f)/det
            Z=(xb*f-xa*g)/det
            d=m.sqrt(1+Y*Y-(a+Z)**2)
            h=(1+Y*Y)/d
            q=(a+Z)/d
            P=-q*Y
            w=h-a*q-b
            F=P+a*Y/d
            Ps=P+a*Y/b
            stress=(P*P-1)/h+b-a*Z/b
            for t,x,e,sg in ((ta,xa,ea(f),1),(tb,xb,eb(g),-1)):
                err=max(err,abs(w*x-F*t-e),abs(b*(Ps*x-stress*t)-sg*e))
    split=0.
    V=4.
    for B in combinations(range(8),4):
        pb=sum(1 if j>=4 else -1 for j in B)/b
        split=max(split,abs(sum(j>=4 for j in B)-(V+b*pb)/2))
    return [err,gap,split]

def shape(x):
    y=min(x,1-x)
    if y<=0: return 0.
    if y>=1/8: return 1.
    s=y*8
    return 1/(1+m.exp(min(500.,1/s-1/(1-s))))

def sample(n,amp=.02):
    def f(u):
        return shape(u*2) if u<.5 else -shape(2*u-1)
    z=[f((i+.5)/n) for i in range(n)]
    A=[ea(1.24*t) for t in z]
    B=[eb(amp*t) for t in z]
    U=m.fsum(A)/n
    Y=U*n/m.fsum(B)
    V=Y*m.fsum(B)/n
    gap=1-max((e-a*1.24*t)/b for e,t in zip(A,z))*max((e+a*amp*t)/b for e,t in zip(B,z))
    if gap<=0: return [0.,gap]
    T=10*(Y+U/b+V/b+4)
    d=V/b
    left=T-d-.25
    right=T-d+1.25
    windows=[(left,right),(left,T+1.25),(T-.25,T+1.25)]
    def total(E,inside):
        lo,hi=E
        return m.fsum(v for x,v in inside if lo<=x<=hi)
    solo=[(T+(i+.5)/n,e/n) for i,e in enumerate(A)]
    joint=[(x-d,v) for x,v in solo]+[(-T+U/b+3+(i+.5)*Y/n,e*Y/n) for i,e in enumerate(B)]
    values=[(total(E,joint)-total(E,solo))/V for E in windows]
    out=m.fsum(v for x,v in joint if not left<=x<=right)-m.fsum(v for x,v in solo if not left<=x<=right)
    missing=m.fsum(v for x,v in solo if x>right)
    return [max(abs(u-v) for u,v in zip(values,[1.,0.,-1.])),gap,d,Y,abs(out),abs(missing/U-1)]

def compute_data():
    s=sample(4096)
    return dict(profiles=profiles(),jets=jets(),windows=s+[abs(s[2]-sample(2048)[2]),-sample(4096,.04)[1]])

replay_data = compute_data
