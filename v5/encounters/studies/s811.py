"""811. One-point checks. No time evolution or field arrays."""
from pathlib import Path
from fractions import Fraction as Q
import cmath, math, json
p=Path(__file__).resolve().parents[1]
a,b=.6,.8

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jet(l):
    f,h=.24,.16
    q=a/b
    H=math.sqrt(1+(q/math.cos(f))**2+l*l+h*h+(l*h)**2)
    return dict(w=H-a*q-b,J=-l*h+a*q*l*h/H,v=l*(1+h*h)*math.cos(f)/H)

def local(B,V,theta):
    zeta=1.2
    z=V*cmath.exp(1j*theta)
    A=B+z
    g=1j*zeta*z
    phase=cmath.exp(-.53j)
    def flux(u):
        return -a*b*(u*A).imag*(u*g).real
    return dict(w=a*a*abs(A)**2/(2*b),flux=(flux(phase)+flux(1j*phase))/2,
                pair=(A.conjugate()*g).imag)

def compute():
    eps=1e-4
    q=a/b
    l,h=.7*eps,-.4*eps
    H=math.sqrt(1+q*q+l*l+h*h+(l*h)**2)
    coeff=(-l*h+a*q*l*h/H)/(l*h)
    L=2.
    H0=math.sqrt(1+q*q+L*L)
    d=math.sqrt(1-(q/H0)**2-(L/H0)**2)
    c=a*a/(2*b)
    k=b*b/(2*a)
    m=Q(-1,3)
    return dict(pos=jet(.51),neg=jet(-.51),coeff=coeff,core=H0-1/b,d=d,
                plus=local(1.4,.8,0.),minus=local(1.4,-.8,0.),
                noB=local(0.,-.8,0.),noF=local(1.4,0.,0.),
                mid=local(1.4,.8,math.pi/2),phase=2*c*k,
                powers=dict(time=str(1+2*m),point=str(2+3*m/2),current=str(14+3*m),
                            l1=str(2-3*Q(1,2)),late=str(-3*m/2)))
