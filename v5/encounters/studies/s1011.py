import cmath as c
import json
import math as m
from pathlib import Path
p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def dot(x,y):
    return (x.conjugate()*y).real

def profile(x):
    sign=1 if x<1.5 else -1
    s=x if sign>0 else x-2
    a=m.sin(m.pi*s)
    b=m.cos(m.pi*s)
    j=sign*2j*m.pi
    w=c.exp(j*s)
    h=a**4
    l=4*m.pi*a**3*b
    z=4*m.pi**2*(3*a*a*b*b-a**4)
    return w*h,w*(l+j*h),w*(z+2*j*l+j*j*h)

def matrix(x,R):
    r=R-x/2
    f,u,v=profile(x)
    y=f/r
    yp=u/r+f/(2*r*r)
    yq=-f/(2*r*r)
    zpp=v/r+u/r**2+f/(2*r**3)
    zpq=-u/(2*r*r)-f/(2*r**3)
    zqq=f/(2*r**3)
    def K(z):
        return z+y*dot(y,z)/(1-abs(y)**2)
    a,b,d=dot(yp,K(yp)),dot(yp,K(yq)),dot(yq,K(yq))
    h=b-.5
    det=a*d-h*h
    slope=a/(-h+m.sqrt(-det))
    H=zpp+a*y+slope*(zpq+b*y)
    L=zpq+b*y+slope*(zqq+d*y)
    def apply(t):
        j=dot(K(yp),t)
        k=dot(K(yq),t)
        return y*(j+slope*k)-(H*(d*j-h*k)+L*(a*k-h*j))/det
    def series(t):
        return (f*dot(u,t)/R**2+(x*f*dot(u,t)+f*dot(f,t)/2
                -v*dot(f,t)-u*dot(u,t))/R**3)
    return apply(1),apply(1j),max(abs(apply(t)-series(t)) for t in (1,1j))

def test(R):
    a=1+0j
    n=256
    for j in (0,2):
        for i in range(n):
            x=j+(i+.5)/n
            u,v,_=matrix(x,R)
            def rhs(t):
                return -(t.real*u+t.imag*v)/n
            k=rhs(a)
            a+=rhs(a+k/2)
    return [R**3*matrix(.37,R)[2],R**3*c.phase(a)]

def bump(s):
    return s*s*(1-s)**2,2*s*(1-s)*(1-2*s),2-12*s+12*s*s

def pair(n):
    tip=0.
    direct=0.
    correction=0.
    size=.4
    dx=size/n
    for sign in (1,-1):
        H=0.
        for i in range(n):
            s=(i+.5)/n
            x=(-1 if sign==1 else 2)+size*(s-.5)
            U,A,D=bump(s)
            h=dh=0.
            for j in range(n):
                t=(j+.5)/n
                y=(2 if sign==1 else -1)+size*(t-.5)
                z=bump(t)[1]
                r=sign*(y-x)/2
                h+=z*z*(r**-6+.5*r**-4)*dx
                dh+=sign*z*z*(3*r**-7+r**-5)*dx
            delta=A*h*dx
            direct+=sign*x*(A*delta-D/size*(H+delta/2)*dx)/2
            H+=delta
            tip+=sign*x*A*A*h*dx
            correction+=sign*.25*(size*U)**2*dh*dx
    return [direct/tip,1+correction/tip]

def angle(beta,k=900):
    weights=[(-1)**i*m.comb(82,i)/2**82 for i in range(83)]
    b=0j
    # Deliberately visible signal for a floating point check of the filter only.
    for j in range(32):
        r=j*.021
        d=0j
        for i,h in enumerate(weights):
            y=r+i*m.pi/k
            d+=h*(c.exp(1j*y)+.002*c.exp(1j*beta)*m.cos(k*y+.31))
        b+=d*d
    return c.phase(b)/2

def compute_data():
    a=.42
    b=-.18
    beta=.017
    return dict(decay=[test(R) for R in (80,160,320,640)],
                exact=-2*m.pi*35/128,
                pair=[pair(n) for n in (80,160,320)],
                axes=[angle(a)-a,angle(b)-b,angle(a+beta)-angle(a)-beta,
                      angle(a+beta)-angle(b+beta)-(a-b)])

replay_data = compute_data
