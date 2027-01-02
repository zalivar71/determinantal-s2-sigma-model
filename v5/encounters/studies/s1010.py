import json
import math as m
from pathlib import Path
p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def dot(x,y):
    return (x.conjugate()*y).real

def jet(R,w,u,v,b,c):
    # Evaluate the radial source using the inverse (p,q) block of g.
    r=R+.43
    Y=w/r
    Yp=u/r+w/(2*r*r)
    Yq=v/r-w/(2*r*r)
    Ypp=b/r+u/r**2+w/(2*r**3)
    Ypq=(v-u)/(2*r*r)-w/(2*r**3)
    Yqq=c/r-v/r**2+w/(2*r**3)
    def G(x,y):
        return dot(x,y)+dot(x,Y)*dot(y,Y)/(1-abs(Y)**2)
    a,h,d=G(Yp,Yp),G(Yp,Yq),G(Yq,Yq)
    det=a*d-(h-.5)**2
    t=(d*(Ypp+a*Y)+a*(Yqq+d*Y))/det
    t+=2*((.5-h)/det+2)*(Ypq+h*Y)-4*h*Y
    return r*t/4

def rates():
    w,u,v,b,c=(.7-.41j,.37+.51j,-.29+.17j,.24-.16j,-.23+.46j)
    goal=-w*dot(u,v)-abs(v)**2*b-abs(u)**2*c
    solo=-w*dot(w,v)/2
    return [[abs(R**2*jet(R,w,u,v,b,c)-goal),
             abs(R**3*jet(R,w,0j,v,0j,c)-solo)] for R in (40,80,160,320)]

def pulse(x,skew):
    h=1/(1-x*x)
    u=1-h
    v=-2*x*h**2
    b=-2*h**2-8*x*x*h**3
    c=-24*x*h**3-48*x**3*h**4
    a=m.exp(u)
    g=a*(1+x*v)
    z=a*(2*v+x*(b+v*v))
    y=a*(3*(b+v*v)+x*(c+3*v*b+v**3))
    return (g*(1+x*skew),z*(1+x*skew)+skew*g,y*(1+x*skew)+2*skew*z)

def integrate(f):
    return (7*f(0)+32*f(.25)+12*f(.5)+32*f(.75)+7*f(1))/90

def probe(axis,sgn,skew=0):
    norm=0.
    cubic=0.
    out=0.
    masked=0.
    n=256
    for i in range(n):
        f,z,t=pulse((2*i+1)/n-1,skew)
        C,V,B=axis*f,axis*z,axis*t
        def rhs(s):
            F=1+s+sgn*1j*(1+s+s*s)
            U=1+sgn*1j*(1+2*s)
            A=sgn*2j
            J=-(F+C)*dot(U,V)-dot(V,V)*A-dot(U,U)*B
            return z*dot(axis*1j,J)
        out+=integrate(rhs)
        masked+=integrate(lambda s:s*(1-s)*rhs(s))
        norm+=z*z
        cubic+=z**3
    return (out/norm,masked/norm,cubic/norm)

def compute_data():
    x,y,_=probe(1,1)
    z,w,_=probe(1j,1)
    flip=probe(1,-1)[0]+probe(1j,-1)[0]
    skew,_,m3=probe(1,1,.6)
    area=integrate(lambda s:(1+s)*(1+2*s)-(1+s+s*s))
    mask=integrate(lambda s:s*(1-s)*(2*s+s*s)-(1-2*s)*(1+s)*(1+s+s*s))
    beta=.57
    return dict(rates=rates(),axes=[x,z,area],edge=[x-z,-5.],
                mask=[2*w,mask],both=[x+z,flip,x+z+flip],
                skew=[skew-x,-2*m3],
                imitation=[R*R*m.sin(beta/R**2)-beta for R in (3,6,12)])

replay_data = compute_data
