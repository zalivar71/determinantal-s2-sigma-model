from fractions import Fraction as F
from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    # inner metric correction and Euler terms for a local jet
    a,b,u,v,m,n=map(F,[2,-1,3,4,1,-2])
    raw=-(a*a+b*b)*(m*u+n*v)+2*(m*a+n*b)*(a*u+b*v)
    def source(x,y,z):
        return (-4*m*(y*y+2*x*z),4*n*y*y-4*b*x*y)
    single=(-4*m*(u*u+2*a*v),-4*(-n*u*u+b*a*u))
    joint=tuple(x-y-z for x,y,z in zip(source(a+u,u+b,v+n),
                  source(a,u,v),source(u,b,n)))
    # polynomial input p_h=s^4-s^5, q_h=s^3+2s^4
    l=F(1,2)
    k=l*l/2
    t=F(2,3)
    r1=6*(24*t-60*t*t)/(l*k**3)
    r2=-2*(6+48*t+k*(3*t*t+8*t**3))/(l*k**3)
    low=1/l+64
    high=(l*l*1024/4-2-1)/l
    flux=(a*a+b*b+u*u)/2+a*b
    return {k:[str(z) for z in g] for k,g in dict(cubic=[raw],single=single,
        joint=joint,inverse=[r1,r2],window=[low,high],flux=[flux]).items()}

replay_data = compute_data
