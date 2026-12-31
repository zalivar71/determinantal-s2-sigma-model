from pathlib import Path
from math import sqrt,sin,cos,exp,pi,fsum
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def integrate(fun,end,n):
    h=end/n
    return (fun(0)+fun(end)+fsum((4 if j%2 else 2)*fun(j*h)
                                  for j in range(1,n)))*h/3


def ball(x,imag=False):
    if not imag and abs(x)>.5:
        return 3*(sin(x)-x*cos(x))/x**3
    term=s=1.
    for i in range(1,11):
        term*=(1 if imag else -1)*x*x/(2*i*(2*i+3))
        s+=term
    return s


def coeff(m):
    def spec(k):
        return k**3*sqrt(k*k+m*m)*ball(3*k)*ball(k/4)**4*ball(k/5)**4

    def tail(t):
        u=m*sin(t)
        return cos(t)**2*(1+3*u)*exp(-3*u)*ball(u/4,True)**4*ball(u/5,True)**4
    return [18/pi*integrate(spec,64,8192),2*m*m/pi*integrate(tail,pi/2,256)]


def local():
    f,q,l,u=.42,.75,.32,.6
    a=q/sqrt(1+q*q)
    b=sqrt(1-a*a)
    def state(z):
        d=cos(f)**2
        H=sqrt((1+d*u**2)*(1+q*q/d)+z*z)
        return H,H-a*q-b,-u*q,-u*(d+q*q)/H
    H=state(l)[0]
    def delta(t):
        x=cos(f+t*l/H)**2-cos(f-t*l/H)**2
        return x*u*u,-x*u/H
    h=1e-5
    dm,dj=((x-y)/(2*h) for x,y in zip(delta(h),delta(-h)))
    return [max(abs(x-y) for x,y in zip(state(l),state(-l))),dm,dj,H]


def first():
    def fields(r,s):
        u=r-s
        return u/(2*r),-u*(1-u*u)**4/(2*r)-(1-u*u)**5/(20*r*r)
    h=1.e-5
    def product(x,y):
        return (x[0]-y[0])*(x[1]-y[1])/(4*h*h)
    return product(fields(2+h,2),fields(2-h,2))+product(fields(2,2+h),fields(2,2-h))


def compute_data():
    A,w,c=2.,.4,1.8
    roots=[(c*w+s*sqrt(c*c-(1-w*w)*A))/(1-w*w) for s in (-1,1)]
    x,m=.6,1.
    val=x+2*m*m/pi*integrate(lambda t:cos(t)**2*x/(x+m*m*sin(t)**2),pi/2,128)
    return dict(roots=roots,local=local(),first=[first()],identity=[val],
                quiet=coeff(0.),slow=coeff(.5),rotating=coeff(1.))

replay_data = compute_data
