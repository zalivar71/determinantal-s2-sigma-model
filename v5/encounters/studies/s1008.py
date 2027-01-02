import json
import math as m
from pathlib import Path

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def dot(u,v):
    return sum(a*b for a,b in zip(u,v))

def jet(V,G):
    a=1+sum(x*x for x,y in G)-V[0]**2
    b=sum(x*y for x,y in G)-V[0]*V[1]
    c=1+sum(y*y for x,y in G)-V[1]**2
    d=m.sqrt(a*c-b*b)
    def L(v):
        x,y=v
        return ((c*x-b*y)/d,(a*y-b*x)/d)
    e=d+dot(L(V),V)-1
    S=[-dot(L(V),x) for x in G]
    Dz=[dot(L(G[2]),x)+(1-d)*(i==2) for i,x in enumerate(G)]
    J=[x-y for x,y in zip(S,Dz)]
    F=V[0]*G[2][1]-V[1]*G[2][0]
    return e-S[2],e+S[2],m.hypot(*J),abs(F)

def local():
    gap=1e6
    for i in range(1,45):
        V=(.48*m.sin(i),.72*m.cos(3*i))
        G=[(m.cos(j+i*.45),m.sin(.7*i-j)) for j in range(3)]
        b,c,q,f=jet(V,G)
        gap=min(gap,b-q,b*c-f*f)
    eps=.02
    b,c,q,f=jet((eps,0),[(0,0),(0,0),(0,eps)])
    v=(2.7,-1.6)
    pure=jet(v,[(0,0),(0,0),(-v[0],-v[1])])
    return [gap,f/m.sqrt(b*c),max(abs(pure[i]) for i in [0,2,3])]

def cross(u,v):
    a,b,c=u
    x,y,z=v
    return (b*z-c*y,c*x-a*z,a*y-b*x)

def advance(x,a,b):
    # Short arc on the unit sphere
    return tuple(t-dot(x,b)*(j+k)/(1+dot(a,b)) for t,j,k in zip(x,a,b))

def loops():
    err=0.
    for u in (0.,.04,.24,.71,m.pi/4,1.31,m.pi/2):
        X,Y=(1.,0.,0.),(0.,1.,0.)
        Q=[0.,0.,0.]
        a=(0.,0.,1.)
        for i,angle in enumerate([0,u,m.pi,m.pi+u]):
            for h in range(1,10):
                th=m.pi*(h if i%2==0 else 9-h)/9
                b=(m.sin(th)*m.cos(angle),m.sin(th)*m.sin(angle),m.cos(th))
                X,Y=advance(X,a,b),advance(Y,a,b)
                normal=cross(a,b)
                Q=[q+t*m.acos(dot(a,b))/m.hypot(*normal) for q,t in zip(Q,normal)]
                a=b
        c,s=m.cos(4*u),m.sin(4*u)
        err=max(err,m.dist(X,(c,s,0)),m.dist(Y,(-s,c,0)),m.hypot(*Q))
    return err

def integrate(f,L):
    return L*(f(0)+4*f(L/2)+f(L))/6

def cap():
    l=1.2
    def u(t,s):
        return .4+.08*t+.1*s+.03*t*s
    def line(t,s,a,b):
        return u(t,s)*((.2+.1*s+.4*t)*a+(1+.1*t)*b)
    def density(t,s):
        return (.08+.03*s)*(1+.1*t)-(.1+.03*t)*(.2+.1*s+.4*t)
    body=integrate(lambda s:integrate(lambda t:density(t,s),l+s),1)
    sides=integrate(lambda t:line(t,0,1,0),l)-integrate(lambda t:line(t,1,1,0),l+1)
    obs=integrate(lambda s:line(l+s,s,1,1)-line(0,s,0,1),1)
    return [abs(body-obs-sides),abs(body-obs),abs(body+obs+sides)]

def station():
    locations=[1.,2.25,4.]
    def pulse(s):
        if not 0<s<1:
            return 0.
        return (1+s)*m.exp(4-1/(s*(1-s)))
    def U(z):
        return pulse(-z)+sum(pulse(z-2*l) for l in locations)
    err=0.
    wrong=flip=0.
    for l in locations:
        for i in range(17):
            s=i/16
            t=l+s
            err=max(err,abs(U(l-t)-pulse(s)),abs(U(l+t)-pulse(s)))
            wrong=max(wrong,abs(U(l+t+.31)-pulse(s)))
            h=1e-5
            for sign in (-1,1):
                a=l+sign*t
                vz=(U(a+h)-U(a-h))/(2*h)
                b,c,q,f=jet((sign*vz,0),[(0,0),(0,0),(vz,0)])
                err=max(err,abs((c-b)/2+sign*vz*vz))
                flip=max(flip,abs(b-c))
    return [err,wrong,flip]

def compute_data():
    gaps=[]
    for a in (.25,.05,.01):
        v=m.sqrt(1-a*a)
        gaps.append(2*(1-v)/a**2)
    return dict(local=local(),loop=loops(),cap=cap(),station=station(),side=gaps)

replay_data = compute_data
