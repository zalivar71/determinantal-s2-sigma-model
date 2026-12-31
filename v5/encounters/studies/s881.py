from math import sqrt,sin,cos,asin,atan,tanh,cosh,pi,floor
import json
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    a=.6
    b=sqrt(1-a*a)
    r,s=.8,.28
    cr,cs=sqrt(1-r*r),sqrt(1-s*s)
    z=(cr+cs)/2
    v=(cr-cs)/2
    # f=e1, f_T=.6 e2, f_X=.8 e3 at one point
    nz=(.6*(r-s)/(2*z),.8*(r+s)/(2*z))
    nt=(.6*(r+s)/2-v*nz[0],.8*(r-s)/2-v*nz[1])
    dot=sum(x*y for x,y in zip(nz,nt))
    u=1+sum(x*x for x in nz)
    d=sqrt(u*(1-sum(x*x for x in nt))+dot*dot)
    mom=[(u*y-dot*x)/d for x,y in zip(nz,nt)]
    h=d+sum(x*y for x,y in zip(mom,nt))
    flux=-sum(x*y for x,y in zip(mom,nz))
    w=h-b-a*mom[0]
    j=flux-a*(flux*mom[0]-nz[0])/h
    data={'edge':[d,h,flux,w*z,j-v*w]}
    for name,e in [('slow',-.21),('fast',.21)]:
        c=sin(asin(a)+e)
        beta=sqrt(1-c*c)
        data[name]=[c,20*(1-b*beta-a*c),c*(20-2/beta),c/beta]
    k=.014
    om=sqrt(1-k*k)
    g=k*sin(om*1.1)/om
    gt=k*cos(om*1.1)
    y=tanh(k*37)
    l=1/cosh(k*37)
    x=g*l
    def phi2(dx,ddx):
        return -4*(ddx/(1+x*x)-2*x*dx*dx/(1+x*x)**2)
    tt=phi2(gt*l,-om**2*x)
    xx=phi2(-k*x*y,k*k*x*(2*y*y-1))
    phi=-4*atan(x)
    rho=y*y*sin(phi/2)**2+l*l*(1+cos(phi/2))
    data['frame']=[tt-xx,rho]
    M=130.
    R=11.
    data['duration']=[k-54*k*k,floor((M-2*R)*om/(2*pi))-1]
    return data

replay_data = compute_data
