from pathlib import Path
from math import sqrt,hypot,pi
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def cross(x,y):
    return [x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]]


def compute_data():
    a,b=.6,.8
    R,r=.75,.69
    V=4*pi*R**3/3
    P,l=.9,.4
    def costs(d,C):
        X=P+l
        t=(P-d)/(X-2*d)
        rows=[]
        for i,k in enumerate((t,1-t)):
            z,v=(X-d,d) if i==0 else (d,X-d)
            for sign in (-1,1):
                n=(1-i,i,0)
                x=[sign*r*j for j in n]
                arm=cross((0,0,1),x)
                mom=[k*R*v*y/(2*r*r) for y in arm]
                mom[2]=k*z/2
                rows.append((mom,cross(x,mom)))
        u=[sum(h[0][i] for h in rows) for i in range(3)]
        j=[sum(h[1][i] for h in rows) for i in range(3)]
        shared=sum(min(max(h[0][2],0),max(h[1][2]/R,0)) for h in rows)
        mass=sum(hypot(*h[0]) for h in rows)
        lim=sum(hypot(h[0][2],h[1][2]/R) for h in rows)
        vols=[V/10+hypot(*h[0]) for h in rows]+[V*.6]
        absolute=[C*w/(V+mass) for w in vols]
        shift=V/b+a*(C-a*V/b)
        cost=sum(hypot(w,x) for w,x in zip(vols,absolute))-shift
        return u+j+[shared,mass,lim,sum(absolute),cost,hypot(V+lim,C)-shift]
    def jet(g,q):
        d=sqrt((1+g*g)/(1+q*q))
        w=(1+g*g)/d-a*q-b
        S=-q*g
        return [w,b*S+a*g,S+a*g/d,g-b*g/d]
    def margin(x,y):
        m=hypot(1.1,.2)
        return hypot(x,y)-(1.1*(x+y)-.9*max(0,min(x,y)))/m
    gap=[margin(x,y) for x,y in [(1.1,.2),(.2,1.1),(-.4,.8),(.2,-.4),(-1,-1)]]
    h=.35
    p0=.01
    W=b*p0*1.08
    j0=h*R*p0
    bounds=[b*(p0+j0/z)-W for z in (R,R+1.5,R+4)]
    # Integral of cos(theta) over a solid cap, radial integral scaled to one.
    cut=a/b*(2*p0*b/(pi*a))*pi*(1-1/2)
    return dict(joint=costs(l,.8),middle=costs(.2,.8),separate=costs(0,.8),
                zero=costs(0,0),jet=jet(-.2,(a+.2*b)/(b-.2*a)),
                opposite=jet(1,.65),gap=gap,window=bounds+[cut,p0-cut])

replay_data = compute_data
