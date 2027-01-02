from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
a=.6
b=m.sqrt(1-a*a)

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def cutoff(r):
    if r<=1: return 1.,0.
    if r>=2: return 0.,0.
    t=r-1
    z=1/(1-t)-1/t
    exp=m.exp(-abs(z))
    return ((1 if z<0 else exp)/(1+exp),
            -exp*(t**-2+(1-t)**-2)/(1+exp)**2)

def bump(r):
    t=(r-1.5)/.4
    if abs(t)>=1: return 0.,0.
    f=m.exp(1-1/(1-t*t))
    return f,-5*t*f/(1-t*t)**2

def vector(x,n):
    if n==2: return (1.,0.,0.)
    return (x[0]+x[2],2*x[0]-.5*x[1],x[1]-.5*x[2])

def probe(x,n):
    r=m.hypot(*x)
    u,k=cutoff(r)
    v=vector(x,n)
    d=sum(s*t for s,t in zip(x,v))
    return [u*t+k/n*(r*t-d*s/r) for s,t in zip(x,v)]

def test(n):
    h=1e-5
    def shift(i,s):
        x=[1.2,.6,.35]
        x[i]+=s
        return probe(x,n)[i]
    div=sum(shift(i,h)-shift(i,-h) for i in range(3))/(2*h)
    x=[.2,.3,.1]
    return [abs(div),m.dist(probe(x,n),vector(x,n))]

def ring(L,sign=1,N=512):
    raw=parts=closed=energy=0.
    for i in range(N):
        r=1+(i+.5)/N
        f,g=bump(r)
        u,k=cutoff(r)
        w=4*m.pi*r*r/N
        raw-=sign*a/b*w*u*(f+r*g/3)
        parts+=sign*a/b*w*r*k*f/3
        closed-=sign*a/b*w*(u*(f+r*g/3)+r*k*f/3)
        for j in range(40):
            z=(2*j+1)/40-1
            q=(f*f*(1-z*z)+(f+r*g)**2*z*z)/L**6
            energy+=w*L**3*q/(40*b*(m.sqrt(1+q)+1))
    return raw,parts,closed,energy

def compute_data():
    x,y,z,w=ring(8)
    u,v,k,s=ring(16,-1)
    h=1e-5
    def family(t):
        return (.7+t)*m.sin(t)*(.4+t)
    lateral=(family(h)-family(-h))/(2*h)
    speed=.8
    H=speed/m.sqrt(3)
    rhs=lambda f:(3*f+speed**2/f-2)/2
    xi=(.02,.02)
    vel=(xi[0],2*xi[1])
    out=b*m.dist(xi,vel)
    return dict(curl=test(2)+test(3),
                shell=[abs(x),abs(x-y),abs(z),abs(x+u),abs(u-v),abs(k)],
                price=[w,s,w/s],
                response=[abs(lateral-.28),abs(rhs(H)-(m.sqrt(3)*speed-1)),
                          min(rhs(.8*H),rhs(1.2*H))-rhs(H)],
                loss=[out/m.hypot(*xi),abs(xi[0]*vel[1]-xi[1]*vel[0])/m.hypot(*xi)**2])

replay_data = compute_data
