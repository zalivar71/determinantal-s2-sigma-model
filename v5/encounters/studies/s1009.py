import math as m
from pathlib import Path
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def dot(x,y):
    return x.real*y.real+x.imag*y.imag

def step(Y,X):
    # L4 on arbitrary radial jets (value, temporal, radial)
    v,t,r=Y
    x,b,c=X
    return (dot(v,t)*(dot(x,t)+dot(v,b))-dot(v,r)*(dot(x,r)+dot(v,c))
            +.5*(dot(t,t)+dot(r,r))*(dot(t,b)+dot(r,c))
            -dot(t,r)*(dot(t,c)+dot(b,r)))

def profile(s,width):
    h=1/(1-s*s)
    a=m.exp(1-h)
    return s*a,(1-2*s*s*h*h)*a/width

def quadrature(n):
    dp,dq=.8/n,1.2/n
    b=.6+.8j
    total=[0.]*4
    kern=[0.]*4
    change=[0.,0.]
    u0=0.
    for i in range(n):
        x=(2*i+1)/n-1
        P=-1+.4*x
        A,Ap=profile(x,.4)
        weight=1+.4*x+.3*x*x
        wx=1+1.5*x
        dh=0.
        for j in range(n):
            y=(2*j+1)/n-1
            q=2.6+.6*y
            B,Bp=profile(y,.6)
            mask=1-.5*y+.7*y*y
            wy=(-.5+1.4*y)/.6
            r=(q-P)/2
            K=r**-6+.5*r**-4
            w=2*m.pi*dp*dq*r*r
            a0=A/r
            b0=B/r
            A0=(a0,Ap/r,-Ap/r-a0/r)
            B0=(b0,Bp/r,Bp/r-b0/r)
            key=2*m.pi*dp*dq*b.real*b.imag*A*A*B*B*K
            for k,f in enumerate((1.,weight,-1.,-mask)):
                kern[k]+=key*f
            dh+=dq*.25*b.real*b.imag*A*B*B*K
            for l,dirb in enumerate((b,-b)):
                Y=tuple(u+dirb*v for u,v in zip(A0,B0))
                act=tuple(complex(0,h) for h in A0)
                bct=tuple(1j*dirb*h for h in B0)
                da=step(Y,act)
                db=step(Y,bct)
                change[l]+=w*da
                total[0]+=.5*w*da
                total[1]+=.5*w*(weight*da+step(Y,(0j,1j*wx*a0,-1j*wx*a0)))
                total[2]+=.5*w*db
                total[3]+=.5*w*(mask*db+step(Y,(0j,1j*dirb*wy*b0,1j*dirb*wy*b0)))
        if not i:
            drop=0.
        drop+=4*m.pi*dp*wx*A*(u0+.5*dp*dh)
        u0+=dp*dh
    return total,kern,change,drop

def table():
    # Finite positive test kernel, not an approximation to an evolution
    K=[[r**-6+.5*r**-4 for r in ((q-z)/2 for q in (2.,3.,3.5))]
       for z in (-1.5,-.5)]
    mu,nu=(.35,.65),(.21,.42,.37)
    y=[1.]*3
    for _ in range(24):
        x=[m/sum(t*v for t,v in zip(row,y)) for row,m in zip(K,mu)]
        y=[nu[j]/sum(t*row[j] for t,row in zip(x,K)) for j in range(3)]
    def scale(u,w,d):
        k=d/sum(v*t for v,t in zip(u,w))
        return [v*k for v in u]
    x=scale(x,(1.,3.),2.)
    y=scale(y,(2.,1.,4.),3.)
    M=[[u*v*t for u,v in zip(row,y)] for t,row in zip(x,K)]
    mass=sum(map(sum,M))
    err=max([abs(sum(row)/mass-t) for t,row in zip(mu,M)]
            +[abs(sum(col)/mass-t) for t,col in zip(nu,zip(*M))]
            +[abs(x[0]+3*x[1]-2),abs(2*y[0]+y[1]+4*y[2]-3)])
    def ratio(U):
        return U[0][0]*U[1][1]/(U[0][1]*U[1][0])
    C=[[0.]*3 for _ in range(3)]
    for i,row in enumerate(M):
        for j,t in enumerate(row):
            a=[float(i==0)-mu[0],float(j==0)-nu[0],float(j==1)-nu[1]]
            for l in range(3):
                for h in range(3):
                    C[l][h]+=t/mass*a[l]*a[h]
    a,b,c=C
    det=sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))
    return [err,abs(ratio(M)-ratio(K)),ratio(M),a[0],a[0]*b[1]-a[1]*b[0],det]

def compute_data():
    T,K,C,d=quadrature(128)
    t,k,c,b=quadrature(64)
    return dict(records=T,kernel=K,single=C,drop=[b,d],table=table(),
                error=[max(abs(u-v) for u,v in zip(T,K)),abs(T[0]+T[2]),
                       max(abs(u-v) for u,v in zip(T,t))])

replay_data = compute_data
