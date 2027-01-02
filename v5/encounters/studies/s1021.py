from pathlib import Path
import json
from math import tanh, sqrt
from random import Random

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))
def mul(s,x):
    return [s*a for a in x]
def add(*xs):
    return [sum(col) for col in zip(*xs,strict=True)]
def cross(a,b):
    return [a[i]*b[j]-a[j]*b[i] for i,j in [(1,2),(2,0),(0,1)]]
def inverse(a):
    s=len(a)
    m=[r+[float(i==j) for j in range(s)] for i,r in enumerate(a)]
    for i in range(s):
        j=max(range(i,s),key=lambda j:abs(m[j][i]))
        m[i],m[j]=m[j],m[i]
        m[i]=mul(1/m[i][i],m[i])
        for j in range(s):
            if j!=i:
                m[j]=add(m[j],mul(-m[j][i],m[i]))
    return [r[s:] for r in m]

def check(G,H,omega,v,domega,dv):
    n=[0.,0.,1.]
    def Gv(v):
        return add(*(mul(v[i],G[i]) for i in range(3)))
    def Hv(a,b):
        return add(*(mul(a[i]*b[j],H[i][j]) for i in range(3) for j in range(3)))
    V=add(cross(omega,n),Gv(mul(-1,v)))
    acc=add(cross(domega,n),Gv(mul(-1,dv)))
    T=[V]+G
    g=[[dot(x,y)+int(i==j)*(-1 if i==0 else 1) for i,y in enumerate(T)] for j,x in enumerate(T)]
    inv=inverse(g)
    tt=add(acc,cross(omega,cross(omega,n)),mul(-2,cross(omega,Gv(v))),Hv(v,v))
    tx=[add(cross(omega,G[i]),*(mul(-v[j],H[i][j]) for j in range(3))) for i in range(3)]
    full=[[tt]+tx]+[[tx[i]]+H[i] for i in range(3)]
    actual=add(*(mul(inv[i][j],full[i][j]) for i in range(4) for j in range(4)))
    L=inverse([r[1:] for r in g[1:]])
    z=[dot(r,g[0][1:]) for r in L]
    w=add(v,z)
    l=1-dot(V,V)+dot(z,g[0][1:])
    trace=add(*(mul(L[i][j],H[i][j]) for i in range(3) for j in range(3)))
    other=add(mul(l,trace),mul(-1,acc),mul(-1,cross(omega,cross(omega,n))),
              mul(2,cross(omega,Gv(w))),mul(-1,Hv(w,w)))
    return max(abs(l*actual[i]-other[i]) for i in range(2)),max(abs(x) for x in actual[:2]),l

def tensor():
    rng=Random(1021)
    def vec(k):
        return [rng.uniform(-k,k) for _ in range(3)]
    worst=0.
    for _ in range(120):
        G=[vec(2.)[:2]+[0.] for _ in range(3)]
        H=[[None]*3 for _ in range(3)]
        for i in range(3):
            for j in range(i+1):
                H[i][j]=H[j][i]=vec(3.)[:2]+[-dot(G[i],G[j])]
        worst=max(worst,check(G,H,vec(.3),vec(.3),vec(1.),vec(1.))[0])
    # n=e3, tangent=e1, plane normal=e2
    exact=[]
    for a,v,c,d,A,B in [(.21,-.36,0.,0.,.26,.15),(0.,0.,.33,-.28,0.,0.)]:
        q=.57
        d0=1-a*a-v*v
        qp=(A-B*q)*(1+q*q) if not d else (1+q*q)*c*d/(1-d*d)
        z=[0.,0.,0.]
        G=[[q,0.,0.],z,z]
        H=[[z]*3 for _ in range(3)]
        H[0][0]=[qp,0.,-q*q]
        exact.append(check(G,H,[d,a,c],[v,0.,0.],[0.,A*d0,0.],[B*d0,0.,0.])[1])
    return [worst,*exact]

A,B=.25,.18
def rates(t):
    m=sqrt(A*A+B*B)
    return mul(tanh(m*t)/m,[A,B])

def slope(x):
    def f(z):
        return (A-B*z)*(1+z*z)
    z=0.
    dt=x/24
    for _ in range(24):
        a=dt*f(z)
        b=dt*f(z+a/2)
        c=dt*f(z+b/2)
        d=dt*f(z+c)
        z+=(a+2*b+2*c+d)/6
    return z
def local(t,x):
    a,v=rates(t)
    q=slope(x)
    u=a-q*v
    d=sqrt(1+q*q-u*u)
    return [(1+q*q)/d,u/d,-q*u/d,d]

def integrate(f,x0,x1):
    N=64
    return mul((x1-x0)/(3*N),add(*(mul(1 if i in (0,N) else 4 if i%2 else 2,f(x0+(x1-x0)*i/N)) for i in range(N+1))))

def edge(speed):
    t=.25
    def sums(t):
        x0=.3+speed*t
        return integrate(lambda x:local(t,x),x0,1+x0)
    dt=1.e-5
    a,v=rates(t)
    y=.3+speed*t
    change=mul(.5/dt,add(sums(t+dt),mul(-1,sums(t-dt))))
    raw=change[0]-dot([a,v],change[1:3])
    correction=speed*(local(t,y+1)[3]-local(t,y)[3])
    i,j=sums(0.),sums(.5)
    return [raw,correction,abs(raw-correction),j[0]-i[0]]

def same():
    t0,t1=-.24,.5
    b0,b1=rates(t0),rates(t1)
    def point(y):
        i,j=local(t0,y),local(t1,y)
        q=slope(y)
        proj=(b1[0]-b0[0]-q*(b1[1]-b0[1]))**2/(1+q*q)
        return i[:3]+j[:3]+[.5*j[0]*(proj+(j[3]-i[3])**2/(1+q*q))]
    z=integrate(point,.3,1.3)
    dp=add(z[4:6],mul(-1,z[1:3]))
    D=z[3]-z[0]-dot(b0,dp)
    gap=2*z[0]*D-(1-max(dot(b0,b0),dot(b1,b1)))*dot(dp,dp)
    x,y=.3,1.3
    r,s=slope(x),slope(y)
    u,w=[data[1]*data[3] for data in [local(t1,x),local(t1,y)]]
    v=(u-w)/(s-r)
    return [abs(D-z[6]),D,gap,abs(v-b1[1])+abs(u+r*v-b1[0])]

def compute_data():
    return dict(tensor=tensor(),edge=[edge(0.),edge(-.6)],same=same())

replay_data = compute_data
