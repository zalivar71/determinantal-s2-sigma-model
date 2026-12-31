from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]
a,b=.6,.8
m=a/b


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def plus(x,y):
    return tuple(i+j for i,j in zip(x,y))


def cross(x,y):
    i,j,k=x
    l,r,s=y
    return (j*s-k*r,k*l-i*s,i*r-j*l)


def seed(B,g):
    ep=1/16
    grad=[b*ep*i for i in g]
    S=[-m*i for i in grad]
    H=math.sqrt(1+dot(grad,grad)+m*m+(ep*B)**2+dot(S,S))
    return [H,H-a*m-b,*S]


def axis(u):
    v=(a+u)/(1+a*u)
    return v/math.sqrt(1-v*v)


def time(k,l):
    h=plus(k,l)
    r=math.sqrt(dot(h,h))
    f,g=[math.sqrt(dot(i,i)+m*m) for i in (k,l)]
    return sum(sign*(1/(r+x)+1/(r-x)) for sign,x in [(1,f-g),(-1,f+g)])/(4*f*g*r)


def d3(v):
    x=(2,1,-1)
    w=(1,2,2)
    a0,a1=cross(x,w),cross(v,w)
    u=dot(a0,a0)
    r=2*dot(a0,a1)/u
    t=dot(a1,a1)/u
    return 6*(3*r*t/4-5*r**3/16)/math.sqrt(u)


def deriv():
    unit=[(1,0,0),(0,1,0),(0,0,1)]
    return [sum((d3(plus(e,v))+d3(plus(e,tuple(-x for x in v)))-2*d3(e))/6
                for v in unit) for e in unit]


def contrast(s):
    wt={0:1,1:s/4,-1:s/4,2:-s/4,-2:-s/4}
    return -sum(r*t*math.exp(-abs(i-j))/abs(i-j)
                for i,r in wt.items() for j,t in wt.items() if i!=j)


def compute_data():
    h=1e-5
    return dict(seed=seed(2,(0,0,0))+seed(-2,(0,0,0))+seed(0,(1,2,0)),
                axis=(axis(h)-axis(-h))/(2*h),
                symbol=[time((1,0,0),k) for k in [(2,0,0),(0,1,1)]],
                line=deriv(),contrast=[contrast(s) for s in (1,-1)])

replay_data = compute_data
