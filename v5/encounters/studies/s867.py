from pathlib import Path
from math import sqrt,fsum
import json
p=Path(__file__).resolve().parents[1]
a,b=.6,.8
k=a/b**2
zero=(0.,0.,0.)


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


def mul(x,r):
    return tuple(v*r for v in x)


def add(*xs):
    return tuple(fsum(c) for c in zip(*xs))


def sub(x,y):
    return add(x,mul(y,-1))


def err(x,y):
    return max(map(abs,sub(x,y)))


def graph():
    ut,g=.18,.29
    v=(a+ut)/(1+a*ut)
    x=b*g/(1+a*ut)
    d=sqrt(1+x*x-v*v)
    res=(-1+a*v)*x/d+b*x
    val=b*(1-1/sqrt(1+g*g-ut*ut))*x
    def rate(t,gap):
        r=t-gap
        s=sqrt(t*t-r*r)
        u=1/(s*sqrt(t))
        grad=t**(-1.5)-r/t*u
        return abs(grad*grad-u*u)/(t**(-1.5)*(abs(u)+abs(grad)))
    return [abs(res-val),rate(64,1),rate(64,32)]


def fields(h):
    q=(a*sqrt(1+h*h)+h)/b
    return sqrt(1+q*q)-b-a*q,q-a/b


def frames():
    # x, w, F, r, j
    data=[((1,2,-1),4,(1,0,1),-.2,(2,1,-1)),
          ((0,1,2),3,(0,1,1),.7,(-1,2,1)),
          ((-1,0,1),5,(2,-2,0),.3,(0,-1,1))]
    def moment(rows):
        W=sum(z[1] for z in rows)
        Q=sum(z[3] for z in rows)
        X=mul(add(*(mul(x,w) for x,w,f,r,j in rows)),1/W)
        V=mul(add(*(f for x,w,f,r,j in rows)),1/W)
        A=add(*(cross(sub(x,X),sub(f,mul(V,w))) for x,w,f,r,j in rows))
        B=add(*(cross(sub(x,X),sub(j,mul(V,r))) for x,w,f,r,j in rows))
        D=add(*(mul(x,r) for x,w,f,r,j in rows))
        I=add(*(j for x,w,f,r,j in rows))
        C=add(*(cross(sub(x,mul(D,1/Q)),j) for x,w,f,r,j in rows))
        return W,Q,X,V,A,B,D,I,C
    W,Q,X,V,A,B,D,I,C=moment(data)
    Z=sub(D,mul(X,Q))
    dz=sub(I,mul(V,Q))
    shift=(1,3,-2)
    drift=(.1,.2,-.3)
    shifted=[(sub(x,shift),w,sub(f,mul(drift,w)),r,sub(j,mul(drift,r))) for x,w,f,r,j in data]
    other=moment(shifted)
    P=add(mul(V,W),mul(I,a))
    M=add(*(cross(x,add(f,mul(j,a))) for x,w,f,r,j in data))
    E=W+a*Q
    K=add(mul(X,W),mul(D,a))
    left=add(mul(add(A,mul(B,a)),E),mul(cross(Z,sub(mul(V,E),P)),a))
    Wu,Qu,Xu,Vu,Au,Bu,*_=moment(data[:2])
    x,w,f,r,j=data[-1]
    y=sub(x,X)
    xi,eta=sub(Xu,X),sub(Vu,V)
    ir=sub(j,mul(V,r))
    ap=sub(sub(A,cross(y,sub(f,mul(V,w))),),mul(cross(xi,eta),Wu))
    bp=sub(sub(sub(B,cross(y,ir)),cross(xi,sub(dz,ir))),
           cross(sub(sub(Z,mul(y,r)),mul(xi,Qu)),eta))
    return [err(A,other[4]),err(B,other[5]),err(C,other[8]),
            err(sub(B,C),cross(mul(Z,1/Q),dz)),
            err(left,sub(mul(M,E),cross(K,P))),err(ap,Au),err(bp,Bu)]


def pair(sign,delta=0):
    w0,p=.02,.009
    w1=(fields(.15)[0]+fields(-.15)[0])/2
    rows=[(0,w0,0),(1,w1,k*w1),(0,*fields(b*k*w0+delta)),
          (2,*fields(sign*b*k*w1)),(-2,*fields(-sign*b*k*w1))]
    W=fsum(w for y,w,r in rows)
    Q=fsum(r for y,w,r in rows)
    X=fsum(y*w for y,w,r in rows)/W
    Y=fsum(y*r for y,w,r in rows)/Q
    v=b*b*p/W
    # limiting moment in common frame, using the straight transport control
    A=fsum((y-X)*w*v for y,w,r in rows)+X*b*b*p
    B=fsum((y-X)*r*v for y,w,r in rows)+X*a*p
    return [W,Q,X,Y,A,B,a*p-Q*v,rows[-1][1]*2,w1]


def compute_data():
    return dict(graph=graph(),frames=frames(),plus=pair(1),minus=pair(-1),
                remove=pair(0),slip=pair(1,.001))

replay_data = compute_data
