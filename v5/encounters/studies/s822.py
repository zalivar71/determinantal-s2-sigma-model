import math,json
from fractions import Fraction as Q
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def compute_data():
    a=.6
    b=math.sqrt(1-a*a)
    v,g=.21,.45
    D=math.sqrt(1+g*g-v*v)
    w=b*((1+g*g)/D-1)
    s=-v*g/D
    # Polynomial (1-x^2)^4, integrated moments via recurrence
    mass=Q(256,315)
    var=Q(1,11)
    fourth=Q(3,143)
    h3=mass*(fourth+12*var-(6*var+8)/22)
    v0=Q(1,4)
    d=5
    ds=-480*v0*2*mass**2/d**6
    higher=4*v0*840*h3*mass/d**8
    # Angular coefficient tests, with integrals divided by pi
    dc,k,lam,angle=1.2,2.,.25,.39
    def read(sign,kap,ang):
        length=2*lam*(dc+sign*kap*float(ds))
        return [length*math.cos(2*ang),length*math.sin(2*ang),abs(length)]
    return dict(w=w,s=s,ds=str(ds),higher=str(higher),one=read(1,k,angle),
                mirror=read(-1,k,angle),joint=read(-1,-k,angle),silent=read(1,0.,angle),
                gap=4*lam*min(dc,k*abs(float(ds))))

replay_data = compute_data
