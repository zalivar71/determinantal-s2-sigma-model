from pathlib import Path
import math
import cmath
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jet(e):
    a,b=.6,.8
    f=e
    h=-2*e
    n,c=math.sin(f),math.cos(f)
    v=a*c
    d=math.sqrt((1+h*h)*(1-v*v))
    pi=d*v/(1-v*v)
    rho=-pi*n
    m3=pi*c-a/b
    z_reconstructed=-(rho*c+m3*n)*c*b/a
    flux=d*h/(1+h*h)
    return [z_reconstructed,flux/h,(flux-b*h*math.cos(2*f))/e**3]

def simpson(g):
    return (g(0)+4*g(.5)+g(1))/6

def moving(x0,v):
    # Test the balance algebra with a translated affine density on a slab
    c,u=.3,.7
    def terms(t):
        R=1+c*t
        center=x0+v*t
        rho=lambda x: 1+x-u*t
        q=R*simpson(lambda z:rho(R*z))
        Y=R*simpson(lambda z:(R*z-center)*rho(R*z))
        moment=(R-center)*(u-c)*rho(R)+center*u*rho(0)
        return Y,v*q+moment-.8*R**2
    return terms(1)[0]-terms(0)[0]+simpson(lambda t:terms(t)[1])

def phase(r):
    a,b=.6,.8
    k=a*r/(b*math.sqrt(b*b-r*r))
    w=math.hypot(a,b*k)
    z=a/w
    ratios=[abs((1-s*z)*cmath.exp(s*.75j*math.pi)) for s in (-1,1)]
    return [b*b*k/w,w-k*r,(b*b/w)**2*(b*b/w-b**4*k*k/w**3),
            ratios[0]-ratios[1]]

def poly(r):
    def k2(x):
        return (.6*x/.8)**2/(.64-x*x)
    t=k2(r)
    return t*(t-k2(.1))*(t-k2(.2))

def compute_data():
    return dict(jet=jet(.01),smaller=jet(.005),
                moving=[moving(0,0),moving(-.5,.9)],
                clock=[simpson(lambda t:(1-t)*(1+2*t))],
                phase=phase(.48),cuts=[poly(x) for x in (0,.1,.2,.4,.5)])

replay_data = compute_data
