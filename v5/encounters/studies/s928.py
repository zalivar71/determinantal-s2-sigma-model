from pathlib import Path
import json
import sympy as sp
from math import sqrt,sin,cos,acos,atan2,pi,hypot

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def zero(*args):
    out=[]
    for a in args:
        b=sp.factor(a)
        if b!=0:
            raise ValueError(b)
        out.append(0)
    return out

def identities():
    c,s,k,m,P,A,B,H,C,S=sp.symbols('c s k m P A B H C S')
    # c=cos f, s=sin f; C=cos xi, S=sin xi
    def phase(a):
        return S*(-sp.diff(a,C))+C*sp.diff(a,S)
    def time(a):
        return (P*(c*sp.diff(a,s)-s*sp.diff(a,c))+s*c*(k**2-m**2/c**4)*sp.diff(a,P)
                   +m*(k**2+1/c**2)*phase(a))/H
    h2=(1+k**2*c**2)*(1+m**2/c**2)+P**2
    q=m*A+B*(P*S-m*s*C/c)
    j=-k*(m*P*B*S+(c*c+m*m)*(A-B*s*C/c))/H
    def circle(a):
        return sp.factor(sp.expand(a).subs(s**2,1-c*c))
    hit={c:B,s:A,S:0,C:1}
    def at(a):
        return sp.expand(circle(a).subs(hit)).subs(A**2,1-B**2)
    res=zero(circle(time(h2)),circle(time(q)+k*phase(j)),
             at(q),at(j),at(time(q))-k**2*m*B*P/H,at(k*phase(q))-k*B*P,
             at(k*(time(q)*phase(j)-phase(q)*time(j)))+(k*B*P/H)**2)
    a,b,u,v,x,y=sp.symbols('a b u v x y',nonzero=True)
    M=sp.Matrix([[a,b],[b,(1+b*b)/a]])
    G=sp.Matrix([[u,x],[v,y]])
    J=sp.Matrix([[0,-1],[1,0]])
    L=G.T*M*J*G
    return res+zero(-L.det()+(u*y-v*x)**2)

def trial(lam):
    B,A=7/25,24/25
    m=lam*B/A
    p=B*sqrt(1/A**2-m*m)
    H=sqrt(2*(1+m**2)+p**2)
    d=1+m*m+p*p
    c=sqrt(2*m*m/(d+sqrt(d*d-4*m*m)))
    qmin=m*A-B*sqrt(p*p+1-c*c)
    return [m*A-B*p,p*p+A*A*(1-m*m/(B*B)),c,qmin,H,sqrt((1+1/A**2)*(1+(m*A)**2))]

def loop():
    B,A=7/25,24/25
    m=.5*B/A
    p=B*sqrt(1/A**2-m*m)
    H=sqrt(2*(1+m**2)+p**2)
    n=512
    def at(t):
        f=acos(B)+.02*cos(t)
        x=.02*sin(t)
        c,s=cos(f),sin(f)
        P=sqrt(p*p+s*s*(1-m*m/(c*c)))
        q=m*A+B*(P*sin(x)-m*s*cos(x)/c)
        j=-(m*P*B*sin(x)+(c*c+m*m)*(A-B*s*cos(x)/c))/H
        return q,j
    angle=0.
    gap=1.
    x,y=at(0.)
    for i in range(1,n+1):
        a,b=at(2*pi*i/n)
        u,v=a-x,b-y
        t=max(0.,min(1.,-(x*u+y*v)/(u*u+v*v)))
        gap=min(gap,hypot(x+t*u,y+t*v))
        angle+=atan2(x*b-y*a,x*a+y*b)
        x,y=a,b
    return [angle/(2*pi),gap,4*.02*pi/n]

def compute_data():
    return dict(identities=identities(),passage=trial(.5),touch=trial(1.),miss=trial(1.5),loop=loop())

replay_data = compute_data
