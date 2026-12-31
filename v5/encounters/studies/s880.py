from pathlib import Path
from math import hypot,sqrt,cos,sin,pi,factorial
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def lin(a,x,b,y):
    return [a*i+b*j for i,j in zip(x,y)]


def compute_data():
    a=.6
    b=sqrt(1-a*a)
    mu=a/b
    def budget(sign):
        W=M=direct=s=ab=0
        for B in (sign*pi,2*pi,sign*pi):
            h=hypot(1,mu,B)
            A=hypot(mu,B)/h
            W+=h-b-a*mu
            direct+=(1-b/h-a*A)*h
            M+=(A-mu/h)*h
            s+=B
            ab+=abs(B)
        return [W,direct,M,s/2,abs(s)/ab]
    n=(.8,0,.6)
    x=(0,.5,0)
    y=(.24,.3,-.32)
    mixed=lin(dot(n,x),y,-dot(y,x),n)
    rate=-(x[0]*y[1]-x[1]*y[0])*2
    # F component of P_x_eta minus P_eta_x
    angle=.71
    f_diff=-sin(angle)/4
    fr=[*mixed,rate,2*(x[0]*y[1]-x[1]*y[0]),f_diff]
    beta=2*pi
    h=(cos(beta),0,sin(beta))
    hp=(-sin(beta),0,cos(beta))
    edge=lin(-.25,h,beta/4,hp)
    centre=lin(2,edge,-.5,h)
    slope=lin(2,edge,.5,(1,0,0))
    coeff=.5*dot(slope,slope)
    corner=[centre[2]/2,coeff,coeff*8/3]
    x0=1.3
    series=sum(x0**j/factorial(j)**2 for j in range(7))
    return dict(pos=budget(1),cancel=budget(-1),frame=fr,corner=corner,series=[series])

replay_data = compute_data
