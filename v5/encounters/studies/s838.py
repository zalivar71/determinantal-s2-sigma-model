from pathlib import Path
from math import sqrt,pi
import json

p=Path(__file__).resolve().parents[1]
a=.5
b=sqrt(1-a*a)


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def jet(s,xi):
    # Local spatial axes m,l,e. Direct matrix C - V V^t.
    U=(1.2,-.4,.7)
    Y=(.6,1.3,-.25)
    V=(.5,-.35)
    K=(.4,.6)
    u=1+dot(U,U)-V[0]**2
    v=1+dot(Y,Y)-V[1]**2
    y=dot(U,Y)-V[0]*V[1]
    d=sqrt(u*v-y*y)
    def pair(z,t):
        return (v*z[0]*t[0]+u*z[1]*t[1]-y*(z[0]*t[1]+z[1]*t[0]))/d
    m,l,_=zip(U,Y)
    h=d+pair(V,V)
    q=pair(K,V)
    S,j=-pair(l,V),-pair(l,K)
    T=pair(m,m)+pair(l,l)+2*(b-d)
    z=[sqrt(2)*(i-s*r)+xi*x for i,r,x in zip(V,K,l)]
    rem=pair(m,m)+(1-xi**2)*pair(l,l)+pair(z,z)+2*s*s*(h-pair(K,K))
    bound=2*sqrt(2)*xi*(S-s*j)-2*((1+s*s)*h-2*s*q-b)
    return [T-bound-rem,rem]


def radius():
    r=.8
    for _ in range(6):
        r-=(r**4+r**3-1)/(4*r**3+3*r*r)
    return r


def score(H,C,R,J,G,vol):
    out=[]
    for sign in (-1,1):
        def f(s):
            return 2*sqrt(2)*sign*(J-s*G)/R-2*((1+s*s)*H-2*s*C-b*vol)
        # Interpolate the quadratic at three points, then compute its maximum.
        x=f(0)
        y=(f(1)-f(-1))/2
        z=(f(1)+f(-1))/2-x
        out.append(x-y*y/(4*z))
    return max(out)


def layers(sign,only=0):
    r=radius()
    V=4*pi/3
    total=0.
    fullJ=fullG=0.
    for eta,R,v in ((1,r,V*r**3),(-1,1,V*(1-r**3))):
        if only and eta!=only:
            continue
        H,C=v*(1+1/b),a*v/b
        J=eta*R*(2-b)*v/sqrt(2)
        G=sign*eta*.01
        total+=score(H,C,R,J,G,v)
        fullJ+=J
        fullG+=G
    return [total,score(V*(1+1/b),a*V/b,1,fullJ,fullG,V),fullJ,fullG]


def compute_data():
    r=radius()
    return dict(jet=jet(-.3,.8)+jet(.75,-.4),layers=layers(-1)+layers(1)+[layers(-1,i)[0] for i in (1,-1)],
                radius=[r**4+r**3,(2-b)/(.95*sqrt(2))],
                shape=[a*a-u/18 for u in (1,16)],cancel=2*(3+7-10)*.17)

replay_data = compute_data
