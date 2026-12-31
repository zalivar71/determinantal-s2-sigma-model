from pathlib import Path
import json
from math import exp, sin, cos, sqrt, fsum, pi
from cmath import exp as cexp

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def sample(N):
    h=2/N
    pos=[-1+(i+.5)*h for i in range(N)]
    raw=[exp(-1/(1-x*x)) for x in pos]
    norm=sqrt(h*fsum(y*y for y in raw))
    return [(x,y*h/norm) for x,y in zip(pos,raw)]

def flux(pts,d,s,X):
    def pair(x):
        y=w=0j
        for r,q in pts:
            v=q*cexp(.5j*(x-r)**2/s)
            y+=v
            w+=v*(1j*(x-r)/s)
        return y,w
    a,aa=pair(X-d/2)
    b,bb=pair(X+d/2)
    return (a.conjugate()*bb+b.conjugate()*aa).imag/(2*pi*s)

def cut(pts,d,s,c):
    def one(r,l):
        q=d+r-l
        z=q*(c-(r+l)/2)/s
        return -(cos(z)+z*sin(z))/(pi*q*q)
    return fsum(u*v*one(r,l) for r,u in pts for l,v in pts)

def slab(pts,d,s,c,w):
    N=64
    step=2*w/N
    result=fsum((1 if j in (0,N) else 4 if j%2 else 2)*
                flux(pts,d,s,c-w+j*step) for j in range(N+1))*step/3
    return result,cut(pts,d,s,c-w)-cut(pts,d,s,c+w)

def far(pts):
    k=.85
    width=1.5
    def h(q):
        return fsum(v*cos(q*r) for r,v in pts)
    C=h(k/2)**2+k*h(k/2)*fsum(v*r*sin(k*r/2) for r,v in pts)
    data=[-C/pi,k*h(0)*h(k)*sin(k*width)/pi]
    for j in (40,41):
        d=2*pi*j/k
        s=d/k
        data.extend([d*d*cut(pts,d,s,0),
                     d*(cut(pts,d,s,d/2-width)-cut(pts,d,s,d/2+width))])
    return data

def jet(e):
    a,b=.6,.8
    fx,ft=e*.45,e*b*(-.7)
    tx,tt=b*.35*e*e,a+.5*e*e
    l=cos(.3*e)**2
    d=sqrt((1+fx*fx-ft*ft)*(1+l*(tx*tx-tt*tt))-l*(fx*tx-ft*tt)**2)
    pf=((1+l*tx*tx)*ft-l*tx*fx*tt)/d
    q=l*((1+fx*fx)*tt-tx*fx*ft)/d
    j=-l*((1-ft*ft)*tx+ft*fx*tt)/d
    S=-pf*fx-q*tx
    return [S/e**2,(S+a/b*tx)/e**2,(S-a*j)/e**2]

def compute_data():
    pts=sample(96)
    v=1.2/sqrt(1.2**2+.75**2)
    d,L,k=12.,7.,3.
    T=sqrt(1.2**2+.75**2)*L*L*d/k
    return dict(slab=list(slab(pts,4.,1.4,1.9,.45)),
                far=far(pts),reverse=list(slab(pts,4.,1.4,-1.9,.45)),
                currents=[(4*j-i)/3 for j,i in zip(jet(.005),jet(.01))],
                multiplier=[v*v,1-.75**2/(1.2**2+.75**2)],
                residence=[T/L/((d/3-1)*L),sqrt(1.2**2+.75**2)*d/k/(d/3-1)])

replay_data = compute_data
