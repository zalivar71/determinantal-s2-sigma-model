"""813. Scalar checks on one jet, one circle and comparison formulas."""
from pathlib import Path
from fractions import Fraction as Q
import math, json
p=Path(__file__).resolve().parents[1]
def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jet():
    a,b=.6,.8
    u,v=.42,-.36
    x,y=-.71,.23
    h=math.sqrt((1+u*u)*(1+v*v)+(1+u*u)*x*x+(1+v*v)*y*y)
    q=.6*x
    def r(t):
        return h-b*(1-t*u*x)-a*(q+t*.6*u)
    return dict(w=h-b-a*q,h=h,rp=r(1),rm=r(-1),r=r(.7),B=u*v)

def circle():
    h=math.sqrt(1+.25)
    m=2*math.pi*(h-.8)
    l=m-2*math.pi*(.6*.5*.25)
    return dict(f=2*math.pi*.25,T=2*math.sqrt(m*l)/.6,turn=1)

def sums():
    R=3.
    j=1.2
    V=4*math.pi*R**3/3
    Q0=-.63
    M=j/R
    q=.75*V+Q0
    D=math.hypot(V+M,q)
    s=q/D
    c=(V+M)/D
    F=D-V/.8-.6*Q0
    h=150.
    X=-.001
    r=h-c*(V+M)-s*(q+X)
    t=(s/c*M-.11+.02)/7
    return dict(F=F,s=s,c=c,defect=h-V/.8-.6*Q0-F,loss=r,
                corrected=(s/c)*V+.11-.02+7*t,curl=((.25-.6**2/2)-(.25-.8**2/2))/.2)

def fractions():
    m=Q(3,8)
    l=Q(3,8)
    f=Q(1,4)
    K=Q(8,7)
    t=(7*K/4)**8
    j=Q(2**12)
    R=Q(2**14)
    d=Q(1)
    M=j/R
    p0=j/(2*(R-d))
    pos1=(2*p0-M)/M**3
    pos2=M*M/(R**3*M**3)
    return dict(sum=str(m+l+f),loss=str(l+2*f),inside=str(m-Q(1,8)),
                minimum=str(t/2-K*(7*K/4)**7),P=str(p0-p0),J=str(2*(R-d)*p0),
                lever=str(pos1),charge=str(pos2),comparison=str(pos1+pos2-Q(1,4)),
                power=str((m-Q(1,8))/(m-Q(1,8)-Q(1,8))))

def wide():
    R=float(2**80)
    M=1/R
    V=4*math.pi*R**3/3
    t=.75/(1+M/V)
    s=t/math.hypot(1,t)
    c=1/math.hypot(1,t)
    return .25+8*c*M/(math.pi*s)+32*s**(-.25)*(c*M)**.25*(8*R)**.125

def compute():
    return dict(jet=jet(),circle=circle(),sums=sums(),exact=fractions(),wide=wide())
