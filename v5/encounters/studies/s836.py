from pathlib import Path
import math,json

p=Path(__file__).resolve().parents[1]
a,b=.6,.8


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def evaluation():
    g=(7,-2,5)
    k=(1,3,-4)
    r,s=5,-8
    C=1+dot(g,g)
    D=1+dot(k,k)
    E=dot(g,k)
    h=math.sqrt(C*D-E*E+r*r*C+s*s*D+2*r*s*E)
    S=[-r*x-s*y for x,y in zip(g,k)]
    d=(C*D-E*E)/h
    Z=sum(((D+r*r)*x*x+2*(r*s-E)*x*y+(C+s*s)*y*y)/h for x,y in zip(g,k))
    R,t=2,1.5
    x=[1.5,-1.,-.5]
    U=[t*x[0]-R*x[1],t*x[1]+R*x[0],t*x[2]]
    m=(R*R+t*t+dot(x,x))*h-2*dot(U,S)
    return [h-Z-3*(b-d),m/h]


def uniform(R,t):
    # Differentiate (4 pi/b) ((R^2+t^2)(R+t)^3/3+(R+t)^5/5).
    # Removed factor 4 pi/b.
    A=R+t
    return (R*R+t*t)*A**2+2*t*A**3/3+A**4


def jet(n,reverse=False):
    q=-n
    if reverse:
        n=-n
    h=math.hypot(1,n)*math.hypot(1,q)
    w=h-b-a*q
    S=-n*q
    j=-n*(1+q*q)/h
    Z=n*n*(1+q*q)/h
    return [(S-a*j)/w,(b*S+a*n)/w,Z/w]


def limit(delta,ratio):
    # ratio = V_R/W, T=R.
    return (1+a)*2**8*(2*(delta+b*ratio)/(1-a)+6*7*ratio/b)/(math.sqrt(2)-1)**2


def compute_data():
    q=a/b
    return dict(strain=evaluation(),background=uniform(2.,1.5),
                jet=jet(1000)+jet(-1000)+jet(1000,True),outside=[limit(1e-7,x) for x in (1e-8,1)],
                added=[math.hypot(1,q+x)-a*(q+x)-b for x in (.02,-.02)])

replay_data = compute_data
