from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def quad(f,a,b,n=256):
    h=(b-a)/n
    return (h/3)*(f(a)+f(b)+m.fsum((2+2*(j%2))*f(a+j*h) for j in range(1,n)))

def step(t):
    if t<=0:
        return 0.,0.
    if t>=1:
        return 1.,0.
    a,b=m.exp(-1/t),m.exp(-1/(1-t))
    v=a/(a+b)
    return v,a*b/(a+b)**2*(t**-2+(1-t)**-2)

def bump(t):
    if not 0<t<1:
        return 0.,0.
    v=m.exp(4-1/(t*(1-t)))
    return v,v*(1-2*t)/(t*(1-t))**2

def K(x):
    return 2*m.atan(m.exp(x))

def cut(L):
    eps=m.exp(-L)
    a=1-L
    def kd(x,h):
        t=x-a
        g,gx=step(t)
        v,vx=bump(t-1)
        return g*K(x)+h*v,g/m.cosh(x)+gx*K(x)+h*vx
    def closure(h):
        return quad(lambda x:m.sin(kd(x,h)[0]),a,a+2)-K(a+2)
    lo,hi=0.,100*eps
    if not closure(lo)<0<closure(hi):
        raise ValueError("tail bracket")
    for _ in range(46):
        h=(lo+hi)/2
        if closure(h)<0:
            lo=h
        else:
            hi=h
    def energy(x):
        angle,dx=kd(x,h)
        return dx**2+m.sin(angle)**2
    excess=quad(energy,a,a+2,1024)-4*m.exp(2*(2+a))/(1+m.exp(2*(2+a)))
    def angle(x):
        return kd(x,h)[0] if x<=0 else m.pi-kd(-x,h)[0]
    # Integrate U from the left over the full transition.
    n=4096
    dx=-2*a/n
    U=Q=0.
    for j in range(n):
        X=a+j*dx
        t0,t1,t2=[angle(X+s*dx) for s in (0.,0.5,1.)]
        U1=U+dx*(m.sin(t0)+4*m.sin(t1)+m.sin(t2))/6
        Q+=dx*m.sin((U+U1)/2)*m.cos(t1)
        U=U1
    return h/eps,excess/eps**2,abs(U-m.pi),abs(Q)

def shift(s,sign):
    return m.log(m.cosh(2*s) if sign>0 else m.cos(2*s))

def pressure(L,sign,s,far=False):
    q=0. if far else shift(s,sign)
    u=2*L if far else L+q
    def f(x):
        # Subtract pi before adding opposite exponential tails.
        ang=-K(-u-x)+sign*K(x-u)
        slope=1/m.cosh(x+u)+sign/m.cosh(x-u)
        return (slope**2-m.sin(ang)**2)*m.exp(2*L)/2
    ref=0. if far else 8*sign*m.exp(-2*q)
    return max(abs(f(x)-ref) for x in (-1.,-0.2,0.,0.6,1.))

def check_transfer(sign,s):
    h=1e-4
    q=shift(s,sign)
    acc=(shift(s+h,sign)+shift(s-h,sign)-2*q)/h**2
    mass=lambda x:1/m.cosh(x-q)**2
    def p(t):
        return 8*sign*m.exp(-2*shift(t,sign))
    v=2*m.tanh(2*s) if sign>0 else -2*m.tan(2*s)
    errors=[abs(acc-p(s)/2),abs(quad(p,0,s)-2*v),
            abs(quad(lambda t:(s-t)*p(t),0,s)/2-q)]
    ranks=[]
    for r in (0.25,1.,1.75):
        lo,hi=-6.,6.
        for _ in range(42):
            x=(lo+hi)/2
            if quad(mass,-16.,x,512)<r:
                lo=x
            else:
                hi=x
        ranks.append(abs(x-m.atanh(r-1)-q))
    windows=[quad(mass,-R,R,512) for R in (1.,7.)]
    for R,W in zip((1.,7.),windows):
        errors.append(abs(W-m.tanh(R-q)-m.tanh(R+q)))
    return q,max(errors),max(ranks),windows

def compute_data():
    tails=[cut(L) for L in (7,9,11)]
    pdef=[max(pressure(L,sign,s) for sign in (-1,1) for s in (0.,0.25,0.5))
          for L in (7,9,11)]
    far=[pressure(L,1,0.,True) for L in (7,9,11)]
    transfers=[check_transfer(sign,0.5) for sign in (1,-1)]
    return dict(correction=[x[0] for x in tails],scaled_excess=[x[1] for x in tails],
                closure_error=max(x[2] for x in tails),vector_error=max(x[3] for x in tails),
                pressure_error=pdef,outer_pressure=far,
                displacement=[x[0] for x in transfers],balance_error=max(x[1] for x in transfers),
                rank_error=max(x[2] for x in transfers),
                windows=transfers[0][3]+transfers[1][3])

replay_data = compute_data
