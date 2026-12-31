from pathlib import Path
from math import sin,cos,pi,sqrt
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def det(a):
    if not a:
        return 1
    return sum((-1)**i*v*det([row[:i]+row[i+1:] for row in a[1:]])
               for i,v in enumerate(a[0]))


def field(x,y,t):
    e=.05
    k=1.5
    def wave(t):
        return e*complex(cos(k*t),sin(k*t))
    w=wave(t)*complex(x,y)
    q=1+abs(w)**2
    def tangent(v):
        r=2*(w.conjugate()*v).real
        z=2*(q*v-r*w)/q**2
        return [z.real,z.imag,-2*r/q**2]
    a=[tangent(v) for v in (1j*k*w,wave(t),1j*wave(t),-1j*k*w)]
    g=[[dot(a[i],a[j])+(-1 if i==0 else 1)*(i==j) for j in range(4)] for i in range(4)]
    d=sqrt(-det(g))
    s=[(-1)**i*det([row[:i]+row[i+1:] for row in g[1:]])/d for i in (0,3)]
    return [d,s[0]-1,s[1],abs(w-wave(t+2*pi/k)*complex(x,y))]


def signs(x):
    return 1 if x>0 else -1


def arcs(delta):
    cuts=sorted({0,2*pi,pi/2,3*pi/2,(pi/2+delta)%(2*pi),(3*pi/2+delta)%(2*pi)})
    total=bad=lost=0.
    for a,b in zip(cuts,cuts[1:]):
        x=(a+b)/2
        area=abs(sin(b)-sin(a))
        total+=area
        if signs(cos(x))!=signs(cos(x-delta)):
            bad+=area
            lost+=b-a
    return [lost/(2*pi),total/(2*pi),bad/total]


def trial(r,local):
    vals=[]
    err=0.
    for i,j in [(0,0),(0,1),(1,0),(1,1)]:
        counts=[0.]*4
        for h in range(8):
            phi=(2*h+1)*pi/8
            x=cos(phi-i*pi/2)
            y=cos(phi-(1-2*j)*pi/4)
            weak=abs(x)<sqrt(.5)
            other=abs(y)<sqrt(.5)
            if (signs(x)*signs(y)!=(-1)**(i*j)) != (weak and other):
                raise ValueError('failure sector')
            if local:
                choices=[(r*2,not weak),(1-2*r,False)] if r<=.5 else [(2*r-1,True),(2-2*r,not weak)]
            else:
                hit=abs((0 if weak else 2)-(3 if other else 1))<2
                choices=[(min(r/.75,4*(1-r)),hit),(max(0,4*r-3),True)]
            for weight,keep in choices:
                if keep:
                    counts[int(x>0)*2+int(y>0)]+=weight/8
        m=sum(counts)
        err=max(err,abs(m-r),abs(counts[0]-counts[3]),abs(counts[1]-counts[2]))
        vals.append((counts[0]+counts[3]-counts[1]-counts[2])/m)
    return [r,sum(vals[:3])-vals[3],err,max(abs(v-vals[0]) for v in vals[1:3]+[-vals[3]])]


def compute_data():
    rows=[arcs(d) for d in (pi/31,pi/4,3*pi/4,pi)]
    return dict(map=field(1,2,.25)+field(2,-3,.5),
                arcs=sum(rows,[]),
                local=sum([trial(r,True) for r in (.25,.5,.75,1)],[]),
                times=sum([trial(r,False) for r in (.5,.75,3/(2+sqrt(2)),1)],[]))

replay_data = compute_data
