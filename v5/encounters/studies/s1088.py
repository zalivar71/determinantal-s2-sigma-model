from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(z):
    if abs(z)>=1:
        return 0.,0.,0.
    h=1/(1-z*z)
    f=m.exp(1-h)
    return f,-2*z*h*h*f,(4*z*z*h**4-2*h*h-8*z*z*h**3)*f

coeff=[(-1.1**2/4)**j/(m.factorial(j)**2) for j in range(16)]
def kernel(w):
    f=g=0.
    for c in reversed(coeff):
        g=g*w+f
        f=f*w+c
    return f,g

def test(n):
    def f(y):
        return bump((y-.5)/.37)
    def A(t):
        return f(t)[0]+2*t/n*m.fsum(y*kernel(t*t-y*y)[1]*f(y)[0]
                    for y in (t*(i+.5)/n for i in range(n)))
    def deriv(t):
        h=.00001
        return (A(t+h)-A(t-h))/(2*h)
    def B(t):
        return f(t)[1]/.37+2*t*t/n*m.fsum(kernel(t*t-y*y)[1]*f(y)[1]/.37
                    for y in (t*(i+.5)/n for i in range(n)))
    return max(abs(deriv(t)-B(t)) for t in (.36,.61,1.3))

def invert(n):
    recovered=[0.]
    for i in range(1,n+1):
        t=i/n
        def term(y):
            return 2*y*kernel(t*t-y*y)[1]
        rhs=bump((t-.5)/.37)[0]+t/n*m.fsum(term(y)*bump((y-.5)/.37)[0]
                    for y in (t*(j+.5)/n for j in range(n)))
        sub=m.fsum(term(j/n)*recovered[j] for j in range(1,i))/n
        recovered.append((rhs-sub)/(1+term(t)/(2*n)))
    return max(abs(x-bump((i/n-.5)/.37)[0]) for i,x in enumerate(recovered))

def free(k):
    def value(t):
        n=512
        total=[]
        for i in range(n):
            y=(i+.5)*t/n
            f,df,_=bump((y-.5)/.37)
            dp=f*m.cos(k*y)+df*m.sin(k*y)/(.37*k)
            total.append(2*(t-y)*kernel(t*t-y*y)[1]*dp)
        return abs(m.fsum(total)*t/n)
    return max(value(i/30) for i in range(1,39))

def natural(n):
    direct=[]
    reduced=[]
    for i in range(n):
        q=.5+(i+.5)/n
        r=5+(3-q)/2
        f,d,h=bump(2*(q-1))
        d*=2
        h*=4
        direct.append(((-4*f*d*d-f*f*h)/r**4-6*f*f*d/r**5-2*f**3/r**6)/2)
        reduced.append(-f*d*d/r**4+2*f**3/(3*r**6))
    return m.fsum(direct)/n,m.fsum(reduced)/n

def balance(n,mark):
    eps=.04
    rows=[]
    for i in range(n):
        y=.5+(i+.5)/n
        r=5+y
        f,d,_=bump(2*(1-y))
        v=2*d/r
        pr=eps*(-v-f/(r*r))
        p0=eps*v
        h0=-mark/6*bump((y-1)/.11)[0]
        u=bump((y-.72)/.1)[0]
        w=bump((y-1.28)/.1)[0]
        rows.append((4*m.pi*r*r/n,p0,m.sqrt(1+pr*pr),h0,u,w))
    a=b=0.
    for _ in range(5):
        e=q=x1=x2=y1=y2=0.
        for mu,P,c,h0,u,w in rows:
            h=h0+a*u+b*w
            p=P+eps**3*h
            r=m.sqrt(1+p*p)
            q+=mu*h
            e+=mu*c*h*(p+P)/((r+m.sqrt(1+P*P))*eps)
            x1+=mu*u
            x2+=mu*w
            y1+=mu*u*c*p/(r*eps)
            y2+=mu*w*c*p/(r*eps)
        det=x1*y2-x2*y1
        a-=(q*y2-e*x2)/det
        b-=(e*x1-q*y1)/det
    return [abs(det),abs(q),abs(e),abs(a)+abs(b)]

def compute_data():
    a,b=natural(384)
    return dict(errors=[test(480),abs(a-b),abs(a-natural(192)[0])],
                natural=[a,b],balance=balance(512,a),
                solve=[invert(n) for n in (64,128,256)],
                free=[free(k) for k in (24,48,96)])

replay_data = compute_data
