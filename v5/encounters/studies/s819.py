import math,json
from pathlib import Path
from fractions import Fraction as Q
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def compute_data():
    # Project onto the instantaneous radial basis at (3,4).
    nr,nt,nz=Q(3,5),Q(12,25),Q(16,25)
    s=Q(2,3)
    ray=s*nt**2/5
    a=1/32
    b=math.sqrt(1-a*a)
    r=1-a
    j=1+a
    iw=-math.log(r)+j*(1-r*r)/2-b*(1-r)
    rw=1-r+j*(1-r**3)/3-b*(1-r*r)/2
    rate=2*j*(1-r)/3-iw/9-2*(1-b)-rw/16
    ends=2*rw-j*(1-r*r)
    def state(omega):
        g=4/3
        d=math.sqrt(1+g*g-omega*omega)
        return [d,omega/d,-omega*g/d,(1+g*g-a*omega)/d-b,(a-omega)*g/d]
    c=r*r
    k=c*2/5
    u=0.6
    t=0.7
    return dict(direction=float(ray),speed=float(s*ray),
                cap=float(s*nr*nz),restart=float(5*nr+Q(1,2)*(nr**2+nt**2))/math.sqrt(float(25+5*nr+Q(1,4)*(nr**2+nt**2))),fast=state(-1),slow=state(0),
                wide=float(Q(1,6)-Q(2,400)-Q(9,128)),
                thin=float(Q(1,3)-Q(2,32)-Q(3,16)),
                rate=rate,ends=ends,ratio=ends/rate,
                beta=(1+k-k*u*u)**(-1.5),arc=2/math.pi/(1+(1+c)*t*t),
                current=a/math.sqrt(1+c),reserve=math.sqrt(2)-1-3*math.pi/40,
                cone=5/9)

replay_data = compute_data
