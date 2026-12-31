from pathlib import Path
from math import sin,cos,pi,sqrt
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def cross(x,y):
    return [x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def rotate(n,x,t):
    return [a*cos(t)+b*sin(t)+c*dot(n,x)*(1-cos(t)) for a,b,c in zip(x,cross(n,x),n)]


def transport(c,k,start):
    # In the co-rotating frame the tangent generator is -c N cross.
    s=sqrt(1-c*c)
    n=[c,s,0]
    x=rotate(n,[-s,c,0],start)
    y=rotate(n,x,-2*pi*k*c)
    return [dot(x,y),dot(n,cross(x,y))]


def work(t):
    a=.6
    f=t*.5
    k=sqrt(1-f*f)
    # tangent rows of G are (2t,t,0) and (-t,3t,0)
    x,y,z=1+5*t*t,t*t,1+10*t*t
    det=x*z-y*y
    h=sqrt(det/(1-a*a*k*k*z/det))
    p,q=h*a*k*z/det,-h*a*k*y/det
    H=sqrt(det+x*p*p+2*y*p*q+z*q*q)
    return [H-a*k*p-sqrt(1-a*a),(x*p+y*q)/H,(y*p+z*q)/H]


def gram(m):
    # two linear nodal functions on z intervals, radial factor 3/8 removed
    def profile(z):
        if z<-1:
            return [(0,0),(z+3,1) if z<-2 else (1,0)]
        if z<1:
            return [((1+z)/2,.5),((1-z)/2,-.5)]
        return [(3-z,-1) if z>2 else (1,0),(0,0)]
    a=b=0
    for l,r in [(-3,-2),(-2,-1),(-1,1),(1,2),(2,3)]:
        for s in (-1,1):
            (g,d),(h,e)=profile((l+r)/2+s*(r-l)/sqrt(12))
            a+=(r-l)/2*((1+m*m)*g*g+d*d)
            b+=(r-l)/2*((1+m*m)*g*h+d*e)
    return a,b


def block(m):
    a,b=gram(0)
    c,d=gram(m)
    single=sqrt(a*c/(a*a-b*b)/(c*c-d*d))
    def norm(sign):
        return max(1/sqrt((a+s*b)*(c+sign*s*d)) for s in (-1,1))
    return [a,b,c,d,single,norm(1),norm(-1)]


def compute_data():
    return dict(loop=sum([transport(.81,k,start) for k,start in [(1,0),(-1,0),(3,.7),(1,1.3)]],[])
                +transport(.81-1/3,3,0),
                work=work(.2)+work(.0005)+work(.00025),
                blocks=block(0)+block(.1)+block(1))

replay_data = compute_data
