from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

a=.61
b=m.sqrt(1-a*a)
q=.54
R=1.2
pi=m.pi

def ray(beta,n):
    # four quadrants, break the integral at the rim
    s=m.sin(beta)
    c=m.cos(beta)
    edge=m.asin(q/s) if s>q else pi/2
    total=0.
    for left,right,cap in [(0.,edge,False),(edge,pi/2,True)]:
        step=(right-left)/n
        for i in range(n):
            z=s*m.sin(left+(i+.5)*step)
            total+=step*c/((1-q)*(1+z) if cap else 1-z*z)
    return 4*total

def grad(beta):
    s=m.sin(beta)
    return -4*m.sqrt(1-(q/s)**2)/(1-q) if s>q else 0.

def angular(n):
    # sample from beta=0 to 0.9 pi by equal increments of nu_3
    vals=[]
    gradnorm=bad=0.
    for i in range(n):
        t=(i+.5)/n
        beta=.9*pi*t
        vals.append(ray(beta,48))
        gradnorm+=abs(grad(beta))*.9*pi*m.sqrt(t*(1-t))/n
        bad+=int(m.sin(beta)>q)/n
    y=m.fsum(vals)/n
    dev=m.fsum(abs(f-y) for f in vals)/n
    return [abs(m.remainder(y,2*pi))/pi,bad,gradnorm/2,dev/(pi*gradnorm/2)]

def price():
    # one outward and one returning meridian, constant slope on each
    z=m.asin(q)
    d1=2*a*(1-m.sqrt(1-q*q))
    d2=b*(m.sqrt(2*z+R/2)-m.sqrt(R/2))**2
    best=0.
    for length in (.08,.4,1.,2.,6.):
        v=2*z/length
        u=0.
        for i in range(512):
            x=length*(i+.5)/512
            h=m.sin(v*min(x,length-x))
            w=m.hypot(b,a*h)*m.hypot(1,v)-b
            u+=(R+x)**2*w*length/512
        best=max(best,R*R*max(d1,d2)/u)
    return [best,abs(d2/b+m.sqrt(2*R*d2/b)-2*z)]

def pole(e):
    T=m.sqrt(2/3)
    X=0.
    for _ in range(6):
        f=1-.5*X*X-1.5*T*T-e*T*X
        g=X+e*T*(1-.5*X*X-.5*T*T)
        ft,fx=-3*T-e*X,-X-e*T
        gt,gx=e*(1-.5*X*X-1.5*T*T),1-e*T*X
        D=ft*gx-fx*gt
        T,X=T-(gx*f-fx*g)/D,X-(ft*g-gt*f)/D
    return [T,X,D,m.hypot(f,g)]

def compute_data():
    d=.00001
    errors=[max(abs((ray(x+d,768)-ray(x-d,768))/(2*d)-grad(x))
                for x in (.12,.8,1.3,1.8,2.4,2.85)),
            abs(ray(.28,256)-2*pi),abs(ray(2.94,256)+2*pi),abs(ray(pi/2,256)),
            abs(m.sin(pi/2)*m.sin(pi/2)-1)]
    vals=angular(600)
    return dict(errors=errors,mean=vals,price=price(),pole=pole(.04),
                resolution=[max(abs(x-y) for x,y in zip(vals,angular(1200)))])

replay_data = compute_data
