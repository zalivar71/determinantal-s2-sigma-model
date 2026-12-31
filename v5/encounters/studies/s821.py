import json,math,cmath
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def compute_data():
    a=.6
    b=math.sqrt(1-a*a)
    v=.21
    p=(.17,-.28,.45)
    t=(a+v)/(1+a*v)
    g=[x*b/(1+a*v) for x in p]
    d=math.sqrt(1+sum(x*x for x in g)-t*t)
    w=(1+sum(x*x for x in g)-a*t)/d-b
    s=[-t*x/d for x in g]
    u,kappa,psi=.13,2.,.31
    k=kappa**2/7
    A=16*u*u/15
    c=[1+u*u,kappa**2-2*u*u,u*u]
    B=sum(h*g/(1+2*i+2*j) for i,h in enumerate(c) for j,g in enumerate(c))
    def obs(hand,xi,zeta):
        chi=psi+xi-zeta
        z=A*(cmath.exp(2j*psi)-hand*k*cmath.exp(2j*chi))
        h=u**4*16/315*(cmath.exp(4j*psi)-cmath.exp(4j*(psi-zeta))
                         -cmath.exp(4j*(psi+xi))+cmath.exp(4j*chi))
        return [B+z.real+h.real,z.imag+2*h.imag,abs(z),u*kappa*hand*4/105*math.cos(2*xi)]
    sep=.34
    shift=math.pi/4-sep/2
    return dict(w=w,s=s,overlap=4.,same=obs(1,0,0),opposite=obs(-1,0,0),
                one=obs(1,sep,0),two=obs(1,shift+sep,shift),
                jac=4*k*math.sin(2*sep),gap=2*A*min(1,k))

replay_data = compute_data
