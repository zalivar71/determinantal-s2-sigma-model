from pathlib import Path
import math as m
import json
p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

a=.61
b=m.sqrt(1-a*a)
mu=a/b
vel=(-.47,0.,.38)
def root(f,l,h):
    if not f(l)<0<f(h):
        raise ValueError('bracket')
    for _ in range(39):
        r=(l+h)/2
        if f(r)>0:
            h=r
        else:
            l=r
    return (l+h)/2

def bump(x):
    if abs(x)>=1:
        return 0.,0.
    z=m.exp(1-1/(1-x*x))
    return z,-2*x*z/(1-x*x)**2

def frame(x,v):
    c=1/m.sqrt(1-v*v)
    z=c*mu*x
    return -m.tanh(z),1/m.cosh(z),c

def columns(x,v,eps):
    C,S,c=frame(x,v)
    u,d=bump(x)
    t=eps*u
    B=eps*d
    A=mu*C
    AA=-mu*mu*c*S*S
    phi=[]
    for j in (1,-1):
        H=t+j*mu*S
        HH=B+j*mu*mu*c*C*S
        L=m.hypot(A,H)
        phi.append((m.atan2(H,A),L,(A*HH-H*AA)/L**2))
    (p,l,dp),(q,r,dq)=phi
    theta=(p-q)/2
    omega=-mu*c*v*S+(dp+dq)/2
    return omega,m.sin(theta),m.cos(theta),(l+r)/2,(l-r)/2

def shoot(v,eps,n,tail=True):
    step=10/n
    grid=[columns((i-n)*step/2,v,eps) for i in range(2*n+1)]
    def mismatch(r):
        c,s=m.cosh(r),m.sinh(r)
        def rhs(i,y):
            g,S,C,X,T=grid[i]
            return g+S*(s*X-c*T)*m.cos(y)+C*(s*T-c*X)*m.sin(y)
        def half(j):
            c0=1/m.sqrt(1-v*v)
            k=(s-c0*v)/(c+c0)
            y=2*m.atan(j*k*m.exp(-5*c0*mu)) if tail else 0.
            h=j*step
            for i in range(n-j*n,n,2*j):
                k1=h*rhs(i,y)
                k2=h*rhs(i+j,y+k1/2)
                k3=h*rhs(i+j,y+k2/2)
                k4=h*rhs(i+2*j,y+k3)
                y+=(k1+2*k2+2*k3+k4)/6
            return y
        return half(1)-half(-1)
    r0=m.atanh(v)
    return b*m.tanh(root(mismatch,r0-.04,r0+.04))

def initial(v,x,eps):
    C,S,c=frame(x,v)
    G=mu*S
    A=mu*C
    B=eps*bump(x)[0]
    p=-B*G
    H=m.sqrt(1+A*A+B*B+G*G+p*p)
    zt=(-A*v*S+(B-p*G)*C)/H
    q=C*A+v*S*B
    j=(p*q-G*v*S)/H
    return zt,H,p,q,p-a*j

def compare(v,n,eps):
    c=1/m.sqrt(1-v*v)
    def drift(e):
        dx=.0001
        ztx=(initial(v,dx,e)[0]-initial(v,-dx,e)[0])/(2*dx)
        return ztx/(mu*mu*c)
    now=(drift(eps)-drift(-eps))/(2*eps)
    after=(shoot(v,eps,n)-shoot(v,-eps,n))/(2*eps)
    dP=m.fsum(initial(v,(2*i+1)/n-1,eps)[2] for i in range(n))*2/(n*eps)
    return [dP,now,after,-b*b*dP/(2*a*c)]

def profile():
    err=mark=angle=units=0.
    for v in vel:
        c=1/m.sqrt(1-v*v)
        for i in range(-80,81):
            x=i/10
            C,S,_=frame(x,v)
            t,H,P,q,J=initial(v,x,0.)
            w=H-a*q-b
            err=max(err,abs(H-1/b),abs(P),abs(J-b*v*w),abs(w-a*mu*S*S))
            D=C*C-S*S
            L=C*C+v*S*S
            R=C*C-v*S*S
            angle=max(angle,abs((D-L*R)**2+4*C*C*S**4/c**2-(1-L*L)*(1-R*R)))
            if i==0:
                mark=max(mark,abs(t),abs(m.hypot(v,S/c)-1))
        dx=40/(c*mu*1024)
        W=m.fsum(initial(v,(i-511.5)*dx,0.)[1]-a*initial(v,(i-511.5)*dx,0.)[3]-b for i in range(1024))*dx
        units=max(units,abs(W-2*a/c))
    return [err,mark,angle,units]

def edge(eps):
    n=512
    G=[bump((2*i+1)/n-1) for i in range(n)]
    Z=m.fsum(u for u,d in G)*2/n
    def slopes(t):
        return [eps*d+t*u/Z for u,d in G]
    def residual(t):
        return a*t-m.fsum(l*l/(b+a*l) for l in slopes(t))*2/n
    d=root(residual,0.,.1)
    v=.38
    new=m.cos(m.acos(v)-d/2)
    err=0.
    total=[]
    for i,l in enumerate(slopes(d)):
        q=(a-b*l)/(b+a*l)
        C,S,_=frame((2*i+1)/n-1,new)
        p=-(l*q*C*C+l*q*S*S)
        H=m.sqrt(1+q*q+l*l+p*p)
        err=max(err,abs(H-(1+l*l)/(b+a*l)),abs(p+mu*l-l*l/(b*(b+a*l))))
        total.append(p)
    return [d,abs(m.fsum(total)*2/n),err,b*(new-v),abs(2*m.acos(new)+d-2*m.acos(v))]

def compute_data():
    data=dict(profile=profile(),edge=edge(.04),half=edge(.02))
    for j,v in enumerate(vel):
        data['case'+str(j)]=compare(v,320,.001)+compare(v,640,.0005)+[(shoot(v,.0005,640,False)-shoot(v,-.0005,640,False))/.001]
    return data

replay_data = compute_data
