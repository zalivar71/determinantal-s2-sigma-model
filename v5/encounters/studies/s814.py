from pathlib import Path
import math, json
from fractions import Fraction as Q
p=Path(__file__).resolve().parents[1]

def encode(x):
    return json.dumps(x,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute():
    a,b=.6,.8
    # G diagonal, K=(k,0), Pi=(x,y).
    k,u,v,x,y=.8,.32,-.27,-.63,.24
    c1,c2=1+u*u,1+v*v
    h=math.sqrt(c1*c2+c1*x*x+c2*y*y)
    V1,V2=c1*x/h,c2*y/h
    A,D,B=c1-V1*V1,c2-V2*V2,-V1*V2
    d=math.sqrt(A*D-B*B)
    L11,L22,L12=D/d,A/d,-B/d
    X=L11*V1+L12*V2
    Y=L12*V1+L22*V2
    H=d+X*V1+Y*V2
    w=H-a*k*X-b
    S1=-u*X
    r=w-.75*(b*S1+a*u*k)
    j1=-u*(X-a*L11*k)
    j2=-v*(Y-a*L12*k)
    z1,z2,z12=u*u*L11,v*v*L22,u*v*L12
    stress=(z1+b-d)+(1-3*.6**2)*(z2+b-d)+(1-3*.8**2)*(b-d)
    jet=dict(h=H,w=w,r=r,j1=j1,j2=j2,z1=z1,z2=z2,z12=z12,stress=stress)
    R,J,dr,g,tau=2.,1.4,.15,.23,.17
    U=4*math.pi*R**3/3
    F=math.hypot(U+J/R,a/b*U-.4)-U/b+.4*a
    rate=g-b*tau/R-b*J*dr/R**2
    y0=.001
    q=a/b-y0/b**2
    H=math.sqrt((1+q*q)*(1+y0*y0))
    W=H-a*q-b
    j=-y0*(q-a*H/(1+y0*y0))
    cut=dict(rate=rate,extra=F-b*J/R,static=j,moving=j-b*W/2,w=W)
    l=Q(3,8)
    d=l+2*Q(1,4)
    exact=dict(holder=str(l+l+Q(1,4)),absorb=str(l/(1-d)),mixed=str(l+d),
               duration=str(1+Q(-1,2)),relative=str(Q(3,2)-3))
    return dict(jet=jet,cut=cut,exact=exact)
