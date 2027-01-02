from pathlib import Path
import math as m
import cmath
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d, sort_keys=True, allow_nan=False, indent=2)+'\n'

def integrate(f,a,b,n=256):
    h=(b-a)/n
    return h/3*(f(a)+f(b)+sum((4 if j%2 else 2)*f(a+j*h) for j in range(1,n)))

def modes(k,v,n):
    t=2.75
    mu=0.8
    w=m.hypot(mu,k)
    def left(s):
        return cmath.exp(-1j*k*v*s)*(mu/w*m.cos(mu*s)*m.cos(w*s)+m.sin(mu*s)*m.sin(w*s))
    def right(s):
        return cmath.exp(-1j*k*v*s)*(mu/w*m.cos(mu*s)*m.sin(w*s)-m.sin(mu*s)*m.cos(w*s))
    x=integrate(left,0,t,n)/t
    y=integrate(right,0,t,n)/t
    return [x.real,x.imag,y.real,y.imag,abs(x)**2+abs(y)**2]

def angle(z):
    mu=0.8
    v=0.6
    k=2*mu*z*v/(1-(z*v)**2)
    if k==0:
        return 0
    w=m.hypot(mu,k)
    return k*k*m.exp(-k*k)*((1+mu/w)/2)**2/(k/w-z*v)/(2*m.pi)

def bands():
    def bump(x):
        return m.exp(-1/(1-x*x)) if abs(x)<1 else 0
    z=integrate(bump,-1,1)
    def profile(c,r):
        return 10*bump(10*(r-c))/(4*m.pi*r*r*z)
    def integrate_bands(f):
        return sum(integrate(lambda r:4*m.pi*r*r*f(r,profile(c,r)*sign,j),
                             c-0.1,c+0.1) for c,sign,j in
                   [(1.3,1,0),(1.8,-1,0),(2.4,1,1),(2.8,-1,1)])
    moments=[integrate_bands(lambda r,y,j:y/r if j==i else 0) for i in range(2)]
    def trial(s):
        def Y(y,j):
            return y*(1 if not j else s*moments[0]/moments[1])
        return [integrate_bands(lambda r,y,j:Y(y,j)),
                integrate_bands(lambda r,y,j:Y(y,j)/r),
                integrate_bands(lambda r,y,j:m.sqrt(1+0.8**2+Y(y,j)**2)-m.hypot(1,0.8))]
    return moments+trial(1)+trial(-1)

def compute_data():
    d={}
    for n in (256,512):
        d['rows'+str(n)]=sum((modes(k,v,n) for k,v in [(0,0),(1,0),(1.5,0.6),(1.5,-0.6)]),[])
    d['static']=[]
    for k in (0.25,1.5,2.5):
        w=m.hypot(k,0.8)
        d['static'].append((0.8/w+1)/(2*(w-0.8))+(0.8/w-1)/(2*(w+0.8)))
    d['radial']=[2*integrate(lambda x:m.exp(-h*x*x)*m.sin(x*x),0,16,4096)/m.pi**2
                 for h in (0.5,0.125)]
    d['shell']=[]
    for D in (3,1.0625):
        c=integrate(lambda x:x,1,D)/integrate(lambda x:x*x,1,D)
        d['shell'].append(4*m.pi*integrate(lambda x:x*x*(1/x-c)**2,1,D))
    d['moving']=[integrate(angle,0,1,512)]
    d['bands']=bands()
    return d

replay_data = compute_data
