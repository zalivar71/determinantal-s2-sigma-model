from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(i):
    # Tangent frame starts in the K direction when K is nonzero.
    a=.2+.075*(i%9)
    s=m.sqrt(1-a*a)
    z=(i%7-3)/3
    k=m.sqrt(1-z*z)
    B=[(m.sin(i+j),m.cos(2*i-j)*.7) for j in range(3)]
    x,y=.49*m.cos(i*.21),.6*m.sin(i*.23)
    aa=1+sum(t*t for t,r in B)-x*x
    bb=1+sum(r*r for t,r in B)-y*y
    ab=sum(t*r for t,r in B)-x*y
    d=m.sqrt(aa*bb-ab*ab)
    lam,off,beta=bb/d,-ab/d,aa/d
    def sq(t,r):
        return lam*t*t+2*off*r*t+beta*r*r
    w=d+sq(x,y)-a*k*(lam*x+off*y)-s
    rem=((s*lam-1)**2+off**2)/lam+a*a*z*z*lam
    return abs(2*w-sq(x-a*k,y)-sum(sq(*v) for v in B)-rem),rem

def model(a,u,case):
    # Synthetic integrated identities, not fields.
    L=m.sqrt(1-u*u)
    j=1 if case==0 else 3
    f=1 if case<2 else 1-a*a/3
    X=L**j*f
    H0=X*(1+j*u*u/L**2)
    I=H0*(1/u**2-1)/(a*.5)
    r=.5
    rx=ru=0.
    if case==3:
        r+=.15*a*u
        rx,ru=.15*u,.15*a
    P=j*u*X/L**2-a*I*ru
    C=(0 if case<2 else 2*a*L**j/3)-a*I*rx
    H=X+u*P
    W=H+a*r*I
    Q=C-r*I
    E=W+a*Q
    J=(P-u*W)/a
    D=J-u*Q
    R=2*W-H-2*X-u*u*W*W/H
    G=R+(u*W-H/u)**2/H
    return X,P,C,H,W,Q,E,D,R,G,I,r,rx,ru

def diff(f,x,h=1e-5):
    return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h)

def integral(f,a,b):
    n=128
    h=(b-a)/n
    return h/3*m.fsum(f(a+i*h)*(1 if i in (0,n) else 2 if i%2==0 else 4) for i in range(n+1))

def test(a,u,case):
    X,P,C,H,W,Q,E,D,R,G,I,r,rx,ru=model(a,u,case)
    j=2-1/u**2
    L=m.sqrt(1-u*u)
    beta=a/L
    xi=m.atanh(u)
    da=diff(lambda t:t**j*model(t,u,case)[0],a)
    du=diff(lambda t:model(a,t,case)[0]/(t*(1-t*t)),u)
    dr=diff(lambda t:model(beta/m.cosh(t),m.tanh(t),case)[0]*m.cosh(t),xi)
    err=max(abs(L*L*P-u*X-a*(u*C+D)),abs(E-X-u*P-a*C),
            abs(G-L*L*H/u**2+2*X),abs(da-a**j*D/u+a**(j-1)*G+a**(j+1)*I*rx),
            abs(du+G/L**4+a*I*ru/(u*L**2)),
            abs(dr+beta*D+beta*I*(-a*u*rx+L**2*ru)))
    def rhs(t):
        A=model(t,u,case)
        return t**j*(A[7]/u-t*A[10]*A[12])-t**(j-1)*A[9]
    area=abs(integral(rhs,a/2,a)-a**j*X+(a/2)**j*model(a/2,u,case)[0])
    tail=abs(da+a**(j-1)*G)
    free=abs(da-a**j*D/u+a**(j-1)*G)
    return err,area,tail,free

def compute_data():
    jets=[jet(i) for i in range(1,29)]
    err=area=0.
    for a in [.2,.31,.4]:
        for u in [.57,.72,.81]:
            for case in range(4):
                e,s,_,_=test(a,u,case)
                err=max(err,e)
                area=max(area,s)
    a,u=.31,.81
    one,two=[model(a,u,c) for c in (0,1)]
    j=2-1/u**2
    rhs=u*(a**j*two[0]-(1-u)*(a/32)**j*two[4])
    lhs=integral(lambda t:t**j*model(t,u,1)[7],a/32,a)
    return dict(local=max(row[0] for row in jets),minimum=min(row[1] for row in jets),
                differential=err,quadrature=area,
                good=[two[7],two[8],two[9]],bad=[one[7],one[9],2*one[4]-2*one[0]-one[3]],
                missing=[test(a,u,1)[2],test(a,u,3)[3]],budget=[lhs,rhs])

replay_data = compute_data
