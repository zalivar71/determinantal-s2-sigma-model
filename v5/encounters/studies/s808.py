"""808. Sequential scalar checks. No field grid."""
import json, math
from fractions import Fraction as Q
from pathlib import Path
p=Path(__file__).resolve().parents[1]
def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def probe(i,x,y,z,t,r=1.):
    x-=t/3
    z-=t/4
    m=math.sin(t)
    h=math.cos(t)
    L=math.sqrt(x*x+y*y+z*z)
    product=m*x+h*z
    coord=x if i==0 else (y if i==1 else z)
    axis=m if i==0 else (0 if i==1 else h)
    val=1.5*product*axis-.5*coord
    if L<=r:
        return val
    u=r/L
    return val*u**4+4*(u**3-u**4)*(1.5*(product/L)**2-.5)*coord

def jet(x,y,z):
    t=1e-5
    def comp(k,i):
        return probe(i,x+k*(i==0),y+k*(i==1),z+k*(i==2),0.)
    div=0.
    for i in range(3):
        div+=(comp(t,i)-comp(-t,i))/(2*t)
    dt=(probe(2,x,y,z,t)-probe(2,x,y,z,-t))/(2*t)
    L=math.sqrt(x*x+y*y+z*z)
    a=1.
    da=b=db=0.
    if L>1:
        a=L**(-4)
        da=-4*a
        b=4*(L**(-3)-a)
        db=4*(-3*L**(-3)+4*a)
    q=1.5*(z/L)**2-.5
    dl=(-x/3-z/4)/L**2
    dq=3*z*(x-.25-z*dl)/L**2
    exact=da*dl*z+a*(1.5*x-.25)+db*dl*q*z+b*(dq*z-q/4)
    return dict(div=div,dt=dt,formula=exact)

def point(r):
    # Unit zz stress at x=(1,0,0). Derivative of the full-space test.
    t=1e-5
    C=(probe(2,1.,0.,t,0.,r)-probe(2,1.,0.,-t,0.,r))/(2*t)
    inner=float(r>1)
    outer=0. if r>1 else (3*r-2)*r**3
    return dict(r=r,inner=inner,end=C,outer=outer)

def compute():
    # Integrals after u=1/z, split at u=3/4 for k and u=2/3 for the point test.
    def kpart(u,sign):
        return 5*u**4/4+12*(u**3/3-u**4/4)+sign*4*(u**4-u**3)
    def atom(u):
        return 3*u**4/4-2*u**3/3
    u=Q(3,4)
    k=kpart(u,-1)+kpart(Q(1),1)-kpart(u,1)
    v=Q(2,3)
    cost=atom(Q(1))-2*atom(v)
    # Continuous test on the common face, with relative momentum transfer.
    left=probe(2,.6,0.,.8,0.)
    right=.8*(1.**(-4))+4*(1.**(-3)-1.**(-4))*(1.5*.8**2-.5)*.8
    face=(left-right)*(.75-.25*.3)
    a,b=.6,.8
    g=.5
    speed=a*math.sqrt(1+g*g)
    d=math.sqrt(1+g*g-speed**2)
    h=(1+g*g)/d
    w=h-a*speed/d-b
    Z=g*g/d
    # z-longitudinal gradient magnitude twice a transverse one, squared ratios.
    xx,yy,zz=1,1,4
    total=xx+yy+zz
    anis=2*(zz-.5*(xx+yy))/total
    tracefree=(zz-.5*(xx+yy))+(xx-.5*(yy+zz))+(yy-.5*(zz+xx))
    r0,r1,bulk,work,ends=1.,4.,.75,.0625,.5
    gap=bulk*math.log(r1/r0)-float(k)*2*work
    T=2*(r1-r0)*ends/gap
    return dict(k=str(k),cost=str(cost),face=face,join=left,initial=dict(d=d,h=h,w=w,Z=Z,
                anis=anis,tracefree=tracefree),inside=jet(.2,-.25,.4),outside=jet(.6,-.3,1.5),
                inner=point(2.),near=point(.8),far=point(.5),
                duration=dict(T=T,short=gap-2*(r1-r0)*ends/(.9*T),
                              long=gap-2*(r1-r0)*ends/(1.1*T)))
