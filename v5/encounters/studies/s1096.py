from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
a=.6
b=m.sqrt(1-a*a)

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(b,x,y,t,u):
    # G=(x e1,y e2,0), Pi=(t,u)
    h=m.sqrt((1+x*x)*(1+y*y)+(1+x*x)*t*t+(1+y*y)*u*u)
    v=(1+x*x)*t/h
    w=(1+y*y)*u/h
    A=1+x*x-v*v
    C=1+y*y-w*w
    d=m.sqrt(A*C-(v*w)**2)
    tr=(x*x*C+y*y*A)/d+3*(b-d)
    direct=b*b*(h-1/b)-tr/3
    squares=((b*h-1)**2+(2*(x*x+y*y)+(x*y)**2-(t*x)**2-(u*y)**2)/3)/h
    return direct,abs(direct-squares)

def traces():
    jets=[jet(b,x,y,t,u) for x in (0.,.4,1.3,4.) for y in (.1,.8,2.)
          for t in (0.,.25,2.,5.) for u in (-1.,.15)]
    s=.4
    x=1/(m.sqrt(3)*s)-1
    t=m.sqrt(3)/s-1
    negative=jet(s,m.sqrt(x),0,m.sqrt(t),0)[0]
    return [max(z[1] for z in jets),min(z[0] for z in jets),-negative]

def masked():
    # An affine phase in the causal interior. L=1.
    k=.38
    omega=.47
    d=m.sqrt(1+k*k-omega**2)
    u=(1+k*k)/d-1/b
    S=-k*omega/d
    stress=[k*k/d+b-d,b-d,b-d]
    t=.37
    def box(t):
        return .7+.11*t+.02*t*t,.06*t*t
    def raw(t):
        r,y=box(t)
        V=(2*r)**3
        return [V*u,V*S,V*y*u,V*y*S]
    r,y=box(t)
    dr=.11+.04*t
    dy=.12*t
    speed=.3-.2*t
    vol=(2*r)**3
    budget=[0.,0.,(S-speed*u)*vol,(sum(stress)-speed*S)*vol]
    for i in range(3):
        for n in (-1.,1.):
            vn=dr+(speed+dy)*n*(i==0)
            z=y+n*r*(i==0)
            f=(2*r)**2*(vn*u-S*n*(i==0))
            g=(2*r)**2*(vn*S-stress[i]*n*(i==0))
            budget[0]+=f
            budget[1]+=g
            budget[2]+=z*f
            budget[3]+=z*g-(i!=0)*(2*r)**2*r*stress[i]
    eps=1e-5
    return [abs((x-y)/(2*eps)-z) for x,y,z in zip(raw(t+eps),raw(t-eps),budget)]

def hidden():
    pi=a/b
    h=m.hypot(1.,pi)
    return [abs(h-1/b),abs(1/h-b),h-b]

def pulse(L,sign):
    W=E=lim=0.
    for i in range(512):
        r=(i+.5)/512
        g=m.exp(1-1/(1-r*r))
        v=a+sign*g/L**3
        h=1/m.sqrt(1-v*v)
        dv=4*m.pi*r*r*(b/8)**3/512
        W+=dv*L**3*((b*h-1)**2+(a*h-v*h)**2)/(2*h)
        E+=dv*L**3*(h-1/b)
        lim+=dv*g*a/b**3
    return W,E/lim

def compute_data():
    w,x=pulse(12,1)
    v,y=pulse(24,1)
    _,z=pulse(24,-1)
    return dict(trace=traces(),balance=masked(),hidden=hidden(),
                pulse=[w/v,abs(x-1),abs(y-1),abs(z+1)])

replay_data = compute_data
