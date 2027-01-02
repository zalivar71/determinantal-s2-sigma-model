from pathlib import Path
import math as m
import cmath
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def geometry(n,a):
    R=6*a**4
    pi=m.pi
    rho=R+a
    # In the orthonormal angular pair the meridian marker moves along theta.
    l,k=a*R/n,rho
    s=a/n
    coef=l*s/(l*l+k*k)
    v=m.hypot(s-coef*l,coef*k)
    hi=2*(R+a)*m.sin(pi/R)
    ang=m.asin(hi/(2*a))
    phi=m.asin(hi/(2*(R-a)))
    lo=2*pi/m.hypot(n*ang/(a*m.sin(ang)),R*phi/((R-a)*m.sin(phi)))
    # label j at the positive half step ends at place (2j+1)*pi/n.
    z=lambda u:cmath.exp(1j*u*pi/n)
    places=[z(2*j+1) for j in range(n)]
    neg=[min(range(n),key=lambda l:abs(places[l]-z(2*j-1))) for j in range(n)]
    end=max(abs(places[l]-z(2*j-1)) for j,l in enumerate(neg))
    motion=max(abs(z(2*j+2)-z(2*((j+1)%n))) for j in range(n))
    budget=2*pi*v
    return [R%n,end,motion,*neg,v,lo,hi,budget/lo]

def law(n,a):
    R=6*a**4
    th=.43
    z=cmath.exp(1j*n*th)
    ur=n*z/a
    urr=n*(n-1)*z/(a*a)
    ut=1j*n*z
    utt=-n*n*z
    radial=urr+ur/a+utt/(a*a)
    rho=R+a*m.cos(th)
    # u_psi,psi=exp(i psi), evaluated on a zero.
    cyl=radial+(m.cos(th)*ur-m.sin(th)*ut/a)/rho+((R/rho)**2-1)*z
    return [abs(radial), (ur.conjugate()*ut).imag,cyl.real,cyl.imag]

def compute_data():
    # G=((1,2,0),(0,1,1)), N_t=(1/2,1/4)
    t,w=.5,.25
    a,b=(3*t-2*w)/14,(-2*t+6*w)/14
    x,y,z=-a,-(2*a+b),-b
    lift=x*x+y*y+z*z+(t+x+2*y)**2+(w+y+z)**2
    arc=[2*r*m.asin(m.hypot(r*m.sin(u),r*(1-m.cos(u)))/(2*r))
         for r,u in ((1.5,.4),(2.,1.3))]
    # Guard for angular distance decreasing along a normal at constant rate.
    def lower(slope):
        u=.8*slope/(1+slope**2)
        return m.hypot(u,.8-slope*u)
    return dict(pair=geometry(2,120),triple=geometry(3,240),
                law=law(2,120)+law(3,240),arc=arc,lift=[lift,a*t+b*w],
                guard=[2*lower(.75)-1.2-2*(.02+e) for e in (.01,.03)])

replay_data = compute_data
