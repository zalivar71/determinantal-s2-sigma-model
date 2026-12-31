from pathlib import Path
from math import sqrt,pi,cos,sin,cosh,sinh,fsum
import json

p=Path(__file__).resolve().parents[1]
a,b,k=.6,.8,.2
m=a/b
M=m*m+k*k
pieces=((-a,3.),(.3,6.))

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def series(x):
    j,d=1.,-.25
    y,w=j,d
    for i in range(1,48):
        j*=-x/(4*i*i)
        d*=-x/(4*i*(i+1))
        y+=j
        w+=d
    return y,w

def angle(x):
    if x==0:
        return 1.,-.25
    r=sqrt(abs(x))
    f,g=(cos,sin) if x>0 else (cosh,sinh)
    y=w=0.
    for j in range(40):
        c=cos((j+.5)*pi/40)
        y+=f(c*r)
        w-=g(c*r)*c/(2*r)
    return y/40,w/40

def simpson(fun,length,n):
    h=length/n
    return h/3*(fun(0)+fun(length)+fsum((2+2*(j%2))*fun(j*h) for j in range(1,n)))

def quad(fun,length,n):
    # Cancel the fourth and sixth powers of the step.
    a0=simpson(fun,length,n)
    a1=simpson(fun,length,2*n)
    a2=simpson(fun,length,4*n)
    return (64*(16*a2-a1)-(16*a1-a0))/(63*15)

def slope(xi,v):
    y=w=0.
    for r,weight in ((1.,.6),(1.2,.4)):
        H=M*(xi+r)
        j,d=angle(H*(v-r))
        y+=weight*j
        w+=weight*H*d
    return 2*y*w

def trace(seq,v):
    u=L=I=xi=neg=slack=deep=drift=first=second=0.
    for P,width in seq:
        s=1+a*P
        T=m*(1+P*P)+2*P/b
        vel=(k*k+m*T)/M
        first+=(vel-s)*quad(lambda x:slope(xi+vel*x,v),width,192)
        second-=s*quad(lambda x:slope(xi+vel*x,v),width,256)
        xi+=width*vel
        u+=width
        L+=width*P
        I+=width*P*P
        slack+=width*(P+a)**2/b**2
        neg=max(neg,I-m*m-slack)
        deep=max(deep,-m*m*(u+1+I+2*L/a))
        drift=max(drift,-M*(xi+1))
    second+=quad(lambda x:slope(x,v),u+m*m*I/M,512)
    return [L,I,neg,deep,drift,xi,k*k*first/a,k*k*second/a]

def field(e,x):
    # Metric diag(-1,1,1,1) + df^2 + cos^2 f dtheta^2
    f=.2*e
    ft=-.7*b*e
    fy=(.4*e,-.3*e,.6*e)
    tht=a+b*b*e*e*x
    thy=(0.,0.,b*e*e*x)
    G2=sum(v*v for v in fy)
    W2=sum(v*v for v in thy)
    C=sum(i*j for i,j in zip(fy,thy))
    c=cos(f)**2
    d=sqrt((1+G2-ft*ft)*(1+c*(W2-tht*tht))-c*(C-ft*tht)**2)
    pf=((1+c*W2)*ft-c*C*tht)/d
    q=c*((1+G2)*tht-C*ft)/d
    S=-pf*fy[2]-q*thy[2]
    h=d+ft*pf+tht*q
    w=h-a*q-b
    return [q,S,w,2*h*w-(b*(q-m))**2-S*S]

def compute_data():
    data={}
    for s,x in [('negative',-15.),('positive',30.)]:
        data[s]=[*series(x),*angle(x)]
    for name,v in [('early',3.),('late',64.)]:
        data[name]=trace(pieces,v)
        data[name+'Reverse']=trace(pieces[::-1],v)
    e=1.e-3
    x=field(e,.7)
    y=field(e,-.3)
    x2,y2=field(2*e,.7),field(2*e,-.3)
    data['moments']=[(16*(i-j)-(l-r))/(12*e**2)
                     for i,j,l,r in zip(x[:3],y[:3],x2,y2)]+[x[3],y[3]]
    data['price']=field(.55,.7)
    return data

replay_data = compute_data
