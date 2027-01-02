from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(t):
    x=1-t*t
    y=np.exp(1-1/x)
    z=-2*t/x**2
    return y,y*z,y*(z*z-2/x**2-8*t*t/x**3)

def transfer(S,n):
    t,a=leggauss(n)
    b,d,dd=bump(t)
    g=t*b
    gp=b+t*d
    gpp=2*d+t*dd
    # f = 2 partial_z bump(|x|), B0 = bump'
    # u = cos(theta) (g'/r+g/r^2) at the meeting
    full=reduced=flat=0.
    for z,b0,b1,weight in zip(t,d,dd,a):
        r=(S+z-t)/2
        h=gp/r+g/r**2
        hp=gpp/r+1.5*gp/r**2+g/r**3
        hs=-.5*gp/r**2-g/r**3
        V=-(2*b0*b1)/r**3+b0*b0/r**4
        U=-4*hp*hs+2*h*h/r**2
        full+=weight*np.dot(a,r*r*(U-h*h)*V)
        flat+=weight*np.dot(a,r*r*(-4*hp*hs-h*h)*V)
        w0=gp+g/r
        w=w0*w0
        ws=-w0*g/r**2
        wss=.5*g*g/r**4+w0*g/r**3
        reduced+=weight*b0*b0*np.dot(a,(r**-6+.5*r**-4)*w-(2*r**-5+r**-3)*ws+2*r**-4*wss)
    scale=(math.pi/3)*S**4
    limit=8*math.pi/3*np.dot(a,gp*gp)*np.dot(a,d*d)
    return list(map(float,(scale*full,scale*reduced,scale*flat,limit)))

def trial(n):
    x,weights=leggauss(n)
    b,d,dd=bump(x)
    fp=2*d+x*dd
    L=np.dot(weights,fp**2)
    raw=fixed=target=angular=upper=0.
    # Average over sphere. Synthetic F=((1+mu)p,(1-mu)p^2), integrate from p=0.
    for i,offset in enumerate((-1.25,1.25)):
        t=4-offset-x
        for mu,wt in zip(*leggauss(8)):
            j=(1+mu)*(1-mu)
            if i==0:
                J=-j*t**3/3
                Zp=2*(1-mu)*t
                div=mu*t**3/6
            else:
                J=2*j*t**3/3
                Zp=-(1+mu)+0*t
                div=mu*t*t/4
            hit=div+fp*J-fp*fp*Zp
            raw+=wt/2*np.dot(weights,fp*hit)/L
            fixed+=wt/2*np.dot(weights,fp*hit+fp**3*Zp)/L
            angular+=wt/2*np.dot(weights,fp*div)/L
        # For a term linear in mu the upper hemisphere contributes its slope / 4.
        upper+=np.dot(weights,fp*(t**3/6 if i==0 else t*t/4))/(4*L)
        target+=np.dot(weights,fp**2*((-2 if i==0 else 4)*t**3/9))/L
    return list(map(float,(raw,fixed,target,angular,upper)))

def compute_data():
    d={}
    for S in (8,32,128):
        hi=transfer(S,192)
        lo=transfer(S,128)
        d['range'+str(S)]=hi+[max(abs(x-y) for x,y in zip(lo,hi))]
    hi=trial(192)
    lo=trial(128)
    d['slice']=hi+[max(abs(x-y) for x,y in zip(lo,hi))]
    c=.6
    s=.8
    d['angles']=[float(2*u*v*d['range32'][1]) for u,v in [(c,s),(c,-s),(0,1),(1,0)]]
    # One meridian, vanishing on both ends, so that the two boundary terms cancel.
    x,a=leggauss(96)
    b,db,_=bump(x)
    X=c*b
    Z=s*b
    d['line']=[float(np.dot(a,-Z*c*db)),float(np.dot(a,X*s*db)),
               float(np.dot(a,X*s*db-Z*c*db))]
    return d

replay_data = compute_data
