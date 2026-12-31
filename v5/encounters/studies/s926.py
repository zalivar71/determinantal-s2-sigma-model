from pathlib import Path
import json
from math import asinh, asin, atan, atanh, sinh, cosh, sin, cos, tan, sqrt, copysign

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def avg(f,a,b):
    return (b-a)*(f(a)+4*f((a+b)/2)+f(b))/6

def test(branch,Q,H,rho,static=False,scale=1.):
    h0=sqrt(1+Q**2)
    l=H*Q/h0**(4/3)
    sig=copysign(1,l if branch=='U' else H)
    def state(s):
        if branch=='U':
            q=tan(atan(Q)-3*sig*s)
            h=sqrt(1+q*q)
            R=1/(abs(l)*h**(1/3))
        else:
            q=copysign(1,Q)/sinh(asinh(1/abs(Q))+3*sig*s)
            h=sqrt(1+q*q)
            R=(Q/q)**(1/3)/abs(H)
        return q,h,R
    def chi(s):
        q,h,R=state(s)
        if static:
            return (asin if branch=='U' else asinh)(rho/R)
        if branch=='D':
            return atanh(abs(H)*rho)
        return asin(rho*abs(Q/q)**(1/3)/R)
    x=0.
    step=1.e-6
    for _ in range(7):
        x-=(x-chi(x))/(1-(chi(x+step)-chi(x-step))/(2*step))
    if abs(x-chi(x))>1.e-13:
        raise ArithmeticError('intersection')
    f=lambda s:s-chi(s)
    g=lambda s:s+chi(s)
    def a(s):
        q,h,R=state(s)
        return q/h
    def clock(s):
        q,h,R=state(s)
        return R*h*scale
    def acceleration(s):
        return (a(s+step)-a(s-step))/scale/avg(clock,s-step,s+step)
    def intervals(z):
        i,j=z(x-step),z(x+step)
        return avg(clock,i,j),avg(lambda s:clock(s)*a(s)/scale,i,j)
    te,pe=intervals(f)
    tr,pr=intervals(g)
    Y=tr/te
    E=Y*abs(acceleration(g(x))/acceleration(f(x)))**.4
    q,h,R=state(x)
    errs=[]
    for side in (-1,1):
        if branch=='U':
            T=R*h
            X=R*(sig*q*sin(x)+side*cos(x))
            lab=q/(h*cos(x))
            slope=-sig*tan(x)
        else:
            T=R*(h*cosh(x)+side*sig*sinh(x))
            X=R*(sig*h*sinh(x)+side*cosh(x))
            lab=q*cosh(x)/h
            slope=-sig*q*sinh(x)/h
        errs.append((-T*T+X*X+(lab*T+slope*X)**2)/R**2)
    return [E,pr/pe,a(2*x)/a(0),x,q,*errs]

def compute_data():
    Q,H,rho=1.2,.4,.1
    d={}
    for branch in 'UD':
        for name,h in [('exp',H),('contract',-H)]:
            d[branch+name]=test(branch,Q,h,rho)
        d[branch+'flip']=test(branch,-Q,H,rho,scale=7.)[:2]
        d[branch+'fixed']=test(branch,Q,H,rho,static=True)[0:1]
        radius=.00001
        d[branch+'near']=[(z-1)/radius for z in test(branch,Q,H,radius)[:2]]
    u,x=.3,.16
    Q=tan(u+3*x)
    l=H*Q/(1+Q*Q)**(2/3)
    R=1/(l*(1+tan(u)**2)**(1/6))
    d['cross']=test('U',Q,H,R*sin(x)*(tan(u)/Q)**(1/3))
    def point(t):
        target=.3+.8*t+.2*t*t
        return (t+target)/2,(target-t)/2
    t=.1
    a,b=point(t)
    v=(point(t+.001)[1]-point(t-.001)[1])/(point(t+.001)[0]-point(t-.001)[0])
    d['imitate']=[a-b,a+b,(1+v)/(1-v)]
    return d

replay_data = compute_data
