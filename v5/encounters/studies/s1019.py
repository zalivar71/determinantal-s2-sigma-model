from pathlib import Path
import json
from math import sin,cos,sqrt,exp

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

lam=.8
k=lam**2/2

def bump(x):
    return exp(1-1/(1-x*x)) if abs(x)<1 else 0.

def slot(u,c):
    w=.17
    x=(u-c)/w
    t=1-x*x
    if t<=0:
        return 0.,0.
    b=bump(x)
    a=-2*x/t**2
    return b*a, b*(a*a-2/t**2-8*x*x/t**3)/w

def incoming(z,h,norm):
    # Direct integration of the sine response to the smooth kernel.
    end=min(1.,z/h)
    A=B=C=0.
    if end>-1:
        steps=160
        dt=(end+1)/steps
        for i in range(steps):
            t=-1+(i+.5)*dt
            m=bump(t)*dt/norm
            y=(z-h*t)/sqrt(k)
            A+=m*sin(y)/sqrt(k)
            B+=m*(1-cos(y))
            C+=m*cos(y)/k
    M=bump(z/h)/(norm*h)
    return A,B,C,M

def compare(n,width):
    h=k*width
    norm=sum(bump(-1+(i+.5)/128) for i in range(256))/128
    tab=[incoming(k*j/n,h,norm) for j in range(-n,n+1)]
    rows=[]
    for i in range(n):
        u=(i+.5)/n
        a,b=slot(u,.25)
        c,d=slot(u,.75)
        rows.append((a+c,b+d,a-c,b-d))
    raw=alternate=smooth=alt_smooth=first=second=0.
    for i,(q,qp,z,zp) in enumerate(rows):
        raw-=q*q/n
        alternate-=z*q/n
        for j,(g,gp,_,_) in enumerate(rows):
            if not (g or gp):
                continue
            F,I,_,M=tab[n+i-j]
            # Mixed source. Primitive in xi taken before the eta integral.
            first+=(qp*F*gp-.5*q*(I*gp+k*g*F))/(n*n)
            second+=(zp*F*gp-.5*z*(I*gp+k*g*F))/(n*n)
            smooth-=k*q*M*g/(n*n)
            alt_smooth-=k*z*M*g/(n*n)
    dif=max(abs(q*q-z*z) for q,_,z,_ in rows)
    return [raw,alternate,smooth,alt_smooth,first,second,dif,max(abs(t[2]) for t in tab),
            max(abs(t[3]-t[0])/k for t in tab)]

def compute_data():
    U=100.
    D=3*k/(2*lam)+sqrt(2*k*U)+1
    w=-2*k
    lower=k*U/2+w-lam*D
    Hstart=lower-k/2
    return dict(margins=[D-3*k/(2*lam)-sqrt(2*k*U),lower-4*k,(Hstart-k)/2,-2*k-(2*w+k)],
                coarse=[compare(256,h) for h in (.2,.1,.05)],
                fine=[compare(512,h) for h in (.2,.1,.05)])

replay_data = compute_data
