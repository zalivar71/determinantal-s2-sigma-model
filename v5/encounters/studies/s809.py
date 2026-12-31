"""809. Scalar identities on individual states, no field integration."""
import json, math
from pathlib import Path
p=Path(__file__).resolve().parents[1]
a,b=.6,.8

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def state(v,g):
    d=math.sqrt(1+g*g-v*v)
    h=(1+g*g)/d
    q=v/d
    S=-q*g
    j=-g/d
    C=(q-a*h)/b
    B=(j-a*S)/b
    L=((v-a)*C+g*B)/b
    iso=b-d-a*(v-a)/b
    return dict(x=(1-a*v)/(b*d),d=d,w=h-a*q-b,L=L,tr=g*g/d+3*iso,
                C=C,B=B,p=S+a*g/b,iso=iso)

def local(wave):
    # A = X.p - lambda U C, flux = T X - lambda U B
    lam=1.1
    def terms(t,r,s,z):
        if wave:
            u=r-b*t
            f=1.2*math.sin(u)
            g=1.2*math.cos(u)
            v=a-b*g
        else:
            g=.4
            v=.82
            f=(v-a)*t+g*r
        m=state(v,g)
        iso=m['iso']
        k=1/(1+r*r+s*s+z*z)
        A=r*m['p']-lam*f*m['C']/b
        F=r*(m['tr']-2*iso)-lam*f*m['B']/b
        rhs=k*(m['tr']-lam*m['L'])-2*k*k*(r*F+iso*(s*s+z*z))
        return k*A,k*F,k*s*iso,k*z*iso,rhs
    h=1e-5
    t,r,s,z=.25,.65,-.3,.4
    dt=terms(t+h,r,s,z)[0]-terms(t-h,r,s,z)[0]
    dr=terms(t,r+h,s,z)[1]-terms(t,r-h,s,z)[1]
    ds=terms(t,r,s+h,z)[2]-terms(t,r,s-h,z)[2]
    dz=terms(t,r,s,z+h)[3]-terms(t,r,s,z-h)[3]
    return dict(lhs=(dt+dr+ds+dz)/(2*h),rhs=terms(t,r,s,z)[4])

def upper(x):
    z=math.sqrt(1-x**(-2))
    return (a+z)/(1+a*z)

def compute():
    lo=state(a,b*math.sqrt(3))
    v=upper(2.)
    hi=state(v,0.)
    h=1e-5
    dx=(state(v+h,0.)['x']-state(v-h,0.)['x'])/(2*h)
    # Spatial Laplacian one.
    rate=dx*(1-v*v)
    c=.8
    u=.37
    X=math.cos(u)
    Y=c*math.sin(u)
    Z=.6*math.sin(u)
    vx=-a*math.sin(u)
    vy=a*c*math.cos(u)
    vz=a*.6*math.cos(u)
    d=math.sqrt(1-vx*vx-vy*vy-vz*vz)
    q=(X*vy-Y*vx)/d
    h=d+(vx*vx+vy*vy+vz*vz)/d
    v=(X*vy-Y*vx)/(X*X+Y*Y)
    D=3*(b-d-a*(v-a)/b)-(v-a)*(q-a*h)/(b*b)
    # N x V/d for fixed latitude at longitudes 0, pi/2.
    norm=math.sqrt(1-(a*c)**2)
    diff=math.hypot(-.6*a*c/norm,.6*a*c/norm)
    return dict(mixed=state(.82,.4),affine=local(False),wave=local(True),
                lo=lo,hi=hi,rate=rate,inside=state(a,b*.75),outside=state(upper(2.2),0.),
                tilted=dict(q=q,h=h,w=h-a*q-b,v=v,D=D,axis=Y*vz-Z*vy,latitude=diff))
