from pathlib import Path
from math import sqrt,exp,cos,fsum
import json

p=Path(__file__).resolve().parents[1]
a,b,k=.6,.8,.8
m=a/b
M2=m*m+k*k
B=k*k*(4/(b*b*M2)-2)
left=(.09,.18)
right=(.135,.27)

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def tempo(z):
    c=(a*(1+z*z)+2*z)/(1+z*z+2*a*z)
    d=sqrt(1-c*c)
    q=c/d
    return (1/d-a*q-b)*(1-z*z),(q-m)*(1-z*z)

def potential(k2,p,q):
    N=m*m+k2
    T=lambda x:m*(1+x*x)+2*x/b
    C=lambda x:m*m*x*x+2*m*x/b
    direct=T(p)*T(q)+k2*(1-p*q)**2-(N+C(p))*(N+C(q))/N
    separate=k2*(-2*p*q+p*p*q*q+C(p)*C(q)/(m*m*N))
    return direct,separate

def kernel(z):
    y,d=1.,-.25
    v,w=y,d
    for i in range(1,12):
        y*=-z/(4*i*i)
        d*=-z/(4*i*(i+1))
        v+=y
        w+=d
    return v,w

def sample(n):
    if n==1:
        return [(0.,1.)]
    pts=[]
    for i in range(n):
        x=(2*i+1)/n-1
        pts.append((.01*x,exp(-1/(1-x*x))))
    total=fsum(w for x,w in pts)
    return [(x,w/total) for x,w in pts]

def gain(ls,rs,n):
    pts=sample(n)
    def field(u,v):
        f=dx=0.
        for r,w in pts:
            j,d=kernel(M2*(u+r)*(v-r))
            f+=w*j
            dx+=w*d*M2*(u-v+2*r)
        return f*dx
    def cell(u,v):
        return fsum(w*h*field(u+x,v+y) for x,w in pts for y,h in pts)
    return fsum((-1)**(i+j)*cell(u,v) for i,u in enumerate(ls) for j,v in enumerate(rs))

def raw(e):
    # f_t, f_z and longitudinal phase jet on the returned side.
    ft,fz=-.4*b*e,.7*e
    tht,thz=a+.3*e*e,.9*e*e
    c=cos(.8*e)**2
    d=sqrt((1+fz*fz-ft*ft)*(1+c*(thz*thz-tht*tht))-c*(fz*thz-ft*tht)**2)
    pf=((1+c*thz**2)*ft-c*fz*thz*tht)/d
    q=c*((1+fz*fz)*tht-fz*thz*ft)/d
    S=-pf*fz-q*thz
    return S/e**2,(S+m*thz)/e**2

def contrast(fun):
    return fsum(i*j*fun(i,j)/4 for i in (-1,1) for j in (-1,1))

def compute_data():
    x,y=left
    u,v=right
    w=.12
    j=tempo(w)
    r=tempo(-w)
    h=1.e-3
    c=1.e-2
    area=gain(left,right,16)
    return dict(tempo=[*j,*r,j[1]+r[1]],
                operator=[*potential(k*k,.12,-.07),*potential(0,.12,-.07),
                          *potential(2/b**2-m**2,h,h),*potential(2/b**2-m**2,-h,-h)],
                mixed=[gain(left,right,1),3*M2**2/32*(x-y)*(u-v)*(x+y-u-v),
                       gain(left,right,8),area,gain(right,left,16),B*area/2],
                edge=[(4*t-s)/3 for t,s in zip(raw(c),raw(2*c))],
                controls=[contrast(lambda i,j:5*i+j+4),contrast(lambda i,j:(i+j)**2),
                          contrast(lambda i,j:i*j*B*area/2+5*i+j+4)])

replay_data = compute_data
