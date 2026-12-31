from pathlib import Path
from math import sin,cos,pi,sqrt,fsum
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def action(i,x):
    return x^(1<<i),(-1)**bin(x% (1<<i)).count('1')


def matrix():
    count=bad=0
    for x in range(16):
        for i in range(4):
            for j in range(4):
                a,sa=action(i,x)
                b,sb=action(j,x)
                c,sc=action(j,a)
                d,sd=action(i,b)
                count+=1
                bad+=int(c!=d or sc*sa+sd*sb!=2*(i==j) or (i==j and c!=x))
    return [count,bad]


def kernel(y):
    def one(j):
        u=(j+.5)*pi/64
        v=cos(u)
        return sin(u)**2*cos(y*v)/64,-sin(u)**2*v*sin(y*v)/64,-sin(u)**2*v*v*cos(y*v)/64
    return [fsum(one(j)[k] for j in range(64)) for k in range(3)]


def integral(fn):
    def quad(n):
        return pi/(3*n)*(fn(0)+fn(pi)+fsum((4 if i%2 else 2)*fn(pi*i/n) for i in range(1,n)))
    return (16*quad(256)-quad(128))/15


def payment(c):
    return [integral(lambda t:cos(t)**2),
            integral(lambda t:2*c*(1+c*t)*((pi-t)/2-sin(2*t)/4)),
            integral(lambda t:((1+c*t)*cos(t))**2)]


def bounds(B):
    t=B**(2/3)
    return t+2*B/sqrt(t)


def compute_data():
    v=1.04
    p0=.04
    u=lambda q:(p0+v*(1-q))/q
    h=(v+p0)/(1+v)
    return dict(matrix=matrix(),kernel=kernel(.75)+kernel(4.5),
                cut=[h,(1+h)/2,u(h),u(2*((1+h)/2)-1),u(.6),u(2*.8-1),
                     bounds(.125),bounds(27.)],
                form=payment(.25)+payment(-.25))

replay_data = compute_data
