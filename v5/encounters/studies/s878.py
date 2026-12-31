from pathlib import Path
from math import hypot,sqrt,pi
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def cross(x,y):
    return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]


def pair():
    D=[0.]*3
    P=[0.]*3
    L=[0.]*3
    for s in (-1,1):
        x=[s*.6,0,.8]
        u=[0,s*.8,.6]
        for j,k in enumerate(cross(x,u)):
            D[j]+=x[j]/2
            P[j]+=u[j]/2
            L[j]+=k/2
    return D+P+L


def intercept():
    E,r=5.,1.
    J=2.4
    K=1.3
    P=3.
    t=(sqrt((r*E)**2-(E*J)**2/(E**2-P**2))-K)/P
    O=(1.,2.,-3.)
    arm=cross(O,(0.,0.,P))
    return [t]+[x-y for x,y in zip((6.,-3.,J),arm)]


def compute_data():
    base=1.25
    v=1/8
    q1=sqrt((base+.1)**2-1)
    q2=sqrt((base-.1)**2-1)
    mu=v*(q1+q2-1.5)
    V=4*pi/3
    c=-mu/hypot(V,mu)
    K=.5*v*(hypot(1,q1)-hypot(1,q2))
    E=V*(1/sqrt(1-c*c)-1)
    signed=v*((.5-1)*(hypot(1,q1)-base)+(-.5-1)*(hypot(1,q2)-base))
    a=.81
    b=.85
    tau=2.3
    h=sqrt((1+tau*a)*(1+tau*b))
    d=(a+b+2*tau*a*b)/(2*h)
    return dict(pair=pair(),separate=[hypot(.6,.6),sqrt((1-.8**2)*(1-.6**2))],
                time=intercept(),signed=[mu,K,E,signed-E,(K/E)**.25],
                derivative=[d-a,h-1-tau*a])

replay_data = compute_data
