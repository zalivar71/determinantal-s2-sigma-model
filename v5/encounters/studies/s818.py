from fractions import Fraction as Q
import math,json
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))

def compute_data():
    a,b,k,n=.6,.8,.8,.6
    u,v,x,y=.47,-.26,-.59,.31
    c1,c2=1+u*u,1+v*v
    h=math.sqrt(c1*c2+c1*x*x+c2*y*y)
    V1,V2=c1*x/h,c2*y/h
    d=math.sqrt((c1-V1*V1)*(c2-V2*V2)-(V1*V2)**2)
    S1,S2=-x*u,-y*v
    w=h-b-a*k*x
    r=w-b*S1-a*k*u
    A=d-b+(a/b)*(k*V1-a)
    f1,f2=-2*a*n*u*V2,2*a*n*v*V1
    Z=(u*u*(c2-V2**2)+v*v*(c1-V1**2))/d
    jet=dict(h=h,w=w,r=r,bhA=b*h*A,f1=f1,f2=f2,Z=Z)
    e=(Q(2,7),Q(3,7),Q(6,7))
    X=(Q(1,8),Q(-1,4),Q(1,4))
    R=Q(3,8)
    def potential(z):
        return [dot(e,z)*u/R for u in z]
    def grad(i,j):
        def read(sign):
            return potential([u+sign*(t==i) for t,u in enumerate(X)])[j]
        return (read(1)-read(-1))/2
    curl=[grad(i%3,j%3)-grad(j%3,i%3) for i,j in ((1,2),(2,0),(0,1))]
    edge=dict(curl=list(map(str,curl)),normal=list(map(str,cross(X,potential(X)))))
    r1,r2,j=.2,.4,.06
    U1,U=4*math.pi*r1**3/3,4*math.pi*r2**3/3
    M1,M2=j/r1,j/r2
    M=M1+M2
    q0=a/b
    C=q0*(U+M)
    def price(V,m,c):
        return math.hypot(V+m,c)-b*V-a*c
    C1=C*(U1+M1)/(U+M)
    parts=price(U1,M1,C1)+price(U-U1,M2,C-C1)
    cost=dict(M=M,parts=parts,base=price(U,0,C),extra=parts-price(U,0,C))
    I1,I2=(2,3,4),(5,4,3)
    v1,v2=(1,3,-2),(-2,1,1)
    rel=Q(0)
    for i,j,k,l in zip(I1,I2,v1,v2):
        omega=Q(i*k+j*l,i+j)
        rel+=i*(k-omega)**2+j*(l-omega)**2
    lam=Q(1,5)
    freq={-4:2*lam,-2:1,2:1,4:2*lam}
    cubic=2*sum(x*y*freq.get(-i-j,0) for i,x in freq.items() for j,y in freq.items())
    g=.7
    d=b*math.hypot(1,g)
    flow=-q0*g+a*g/d
    return dict(jet=jet,edge=edge,cost=cost,rel=str(rel),cubic=str(cubic),flow=flow,
                any_time=(1-2*r2)*(2*b/(3*(128+16*r2+32*r2/.5)))**2,
                repeat=(1-2*r2)*(2*b/(3*(128+16*r2)))**2)

replay_data = compute_data
