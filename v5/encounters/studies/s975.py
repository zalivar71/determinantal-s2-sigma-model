from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def surface(x,b,n=1200):
    def sample(mu):
        l=m.sqrt(1+x*x-2*x*mu)
        u=l-1
        z=1-4*u*u
        # F(u)=(1+b*u)*(1-4*u^2)^6 near the sampled arguments
        g=(1+b*u)*z**6
        gt=b*z**6-48*u*(1+b*u)*z**5
        gtt=-96*b*u*z**5+(1+b*u)*(-48*z**5+1920*u*u*z**4)
        dr=(1-x*mu)/l
        def term(a,c):
            return (-a-c)/l-dr*(c/l-a/l**2)
        return term(g,gt),term(gt,gtt)
    rows=[sample(-1+2*j/n) for j in range(n+1)]
    return [m.fsum(row[k]*(1 if j in (0,n) else 4 if j%2 else 2)
                   for j,row in enumerate(rows))/(3*n) for k in (0,1)]

def shoot(a,w,n=320):
    # State f, p=A f'/B, integral of J projected onto e(0).
    h=1/n
    def rhs(r,y):
        f,k,z=y
        u,v=m.sin(f),m.cos(f)
        den=m.sqrt(1-w*w*u*u-k*k)
        src=w*w*u*v/den
        return k/den,(-2*k/r-src if r else -src/3),-w*u*v/den
    y=[a,0.,0.]
    for i in range(n):
        def step(q,t):
            return rhs((i+t)*h,[v+h*t*d for v,d in zip(y,q)])
        k1=rhs(i*h,y)
        k2=step(k1,.5)
        k3=step(k2,.5)
        k4=step(k3,1)
        y=[v+h*(a1+2*a2+2*a3+a4)/6 for v,a1,a2,a3,a4 in zip(y,k1,k2,k3,k4)]
    return [y[0],rhs(1,y)[0],2*y[2]]

def compute_data():
    a=.025
    w0,w1=3.,3.3
    x0=shoot(a,w0)[0]
    for _ in range(6):
        x1=shoot(a,w1)[0]
        if abs(x1)<1.e-14:
            break
        w0,w1,x0=w1,w1-x1*(w1-w0)/(x1-x0),x1
    v=.9
    tau=.25
    rho=.01
    return dict(surface=surface(.18,.4)+surface(.18,-.7),
                node=[w1]+shoot(a,w1),linear=shoot(.0001,m.pi),
                cone=[m.sqrt(1-.6**2),v,rho+v*tau+1-tau,rho+v*tau+2-tau])

replay_data = compute_data
