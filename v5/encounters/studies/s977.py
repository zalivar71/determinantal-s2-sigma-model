from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
a=.75
n=200
rho=.76
b=m.sqrt(1-a*a)
v0=1-(a*rho)**2
N=512

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def radial(s):
    return m.sinh(m.asinh(b*rho)+b*s/n)/b

def ode(smax):
    h=smax/N
    y,v=0.,m.sqrt(v0)
    def f(s,y):
        return ((a*radial(s))**2-1)*y
    yield 0.,y,v
    for i in range(N):
        s=i*h
        j=f(s,y)
        d=v+h*j/2
        k=f(s+h/2,y+h*v/2)
        e=v+h*k/2
        l=f(s+h/2,y+h*d/2)
        g=v+h*l
        t=f(s+h,y+h*e)
        y,v=y+h*(v+2*d+2*e+g)/6,v+h*(j+2*k+2*l+t)/6
        yield (i+1)*h,y,v

def root():
    def at(x):
        for _,y,v in ode(x):
            pass
        return y
    u,w=3.65,4.1
    r=at(u)
    for _ in range(7):
        t=at(w)
        if abs(t)<2e-14:
            break
        u,w,r=w,w-t*(w-u)/(t-r),t
    return w

def samples(X,parts):
    for part in range(parts):
        seq=ode(X) if not part else ((i*X/N,0.,0.) for i in range(N+1))
        for i,(s,y,q) in enumerate(seq):
            weight=(1 if i in (0,N) else 2 if not i%2 else 4)/(3*N)
            r=radial(s+part*X)
            yield weight,r*r,y,q

def expansion(X,parts):
    def row(w,t,y,q):
        B=1+b*b*t
        V=1-a*a*t
        g=q*q+V*y*y
        return w*(V*y**4/6-g*g/(8*B)),w*a*t*(y*y-g/(2*B)),w*t*(1+a*a*t/B)
    c,d,k=map(m.fsum,zip(*(row(*s) for s in samples(X,parts))))
    return [c,d,k,c+d*d/(2*k)]

def actual(X,parts,eps):
    seq=[]
    for wt,t,y,q in samples(X,parts):
        B=1+b*b*t
        Y=m.sin(eps*y)**2
        seq.append((wt,t,B,Y,(eps*q)**2/B))
    def quantities(w):
        for wt,t,B,Y,l in seq:
            u=(-(1-a*a*t)*Y+(a-w)*(a+w)*t*(1-Y))/B
            h=m.sqrt((1+l)*(1+u))
            Q=w*t*(1-Y)*(1+l)/h
            dq=Q-a*t
            derivative=t*(1-Y)*(1+l)/h*(1+w*w*t*(1-Y)/(B*(1+u)))
            price=B*(l+u+l*u)/(1+h)+(w-a)*Q
            yield wt*dq,wt*derivative,wt*price
    w=a
    for _ in range(6):
        res,dk,cost=map(m.fsum,zip(*quantities(w)))
        if abs(res)<1e-14:
            break
        w-=res/dk
    return [(w-a)/eps**2,res,cost/eps**4]

def compute_data():
    x=root()
    return dict(geometry=[x,n*rho,n*radial(x),n*radial(3*x)],
                narrow=expansion(x,1),wide=expansion(x,3),
                inner=actual(x,1,.04)+actual(x,1,.02),
                outer=actual(x,3,.04)+actual(x,3,.02))

replay_data = compute_data
