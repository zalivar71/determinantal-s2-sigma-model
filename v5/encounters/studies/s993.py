from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def B(t):
    return t/m.hypot(t,1)
def b(t):
    return m.hypot(t,1)**-3
def f(t,r,T):
    x,y=t+r,t-r
    if y>0:
        X,Y=m.hypot(x,1),m.hypot(y,1)
        return (x+y)/((x*Y+y*X)*X*Y)-1/(64*T)
    return (B(x)-B(y))/(2*r)-1/(64*T)
def radius(t,T):
    lo,hi=0.,t
    for _ in range(70):
        r=(lo+hi)/2
        if f(t,r,T)>0:
            hi=r
        else:
            lo=r
    return (lo+hi)/2

def A(s):
    if s<=0:
        return 0.
    return s*m.sqrt(1-s*s/4) if s<m.sqrt(2) else 1.
def bounds(T,q):
    h=q*T
    D=m.sqrt(h)
    a=m.sqrt((64*T)**(2/3)-1)
    e=(m.sqrt(T*D)+D+2*a)/T
    low=max(0.,A(q-e)-1000/D)
    high=min(1.,A(q+e)+1000/D)
    return [q,e,low/q,high/q,max(0.,2*low-1)]
def compute_data():
    T=2.**12
    a=m.sqrt((64*T)**(2/3)-1)
    n=64
    cost1=2*m.pi*m.fsum(m.sin((k+.5)*m.pi/(2*n))**4 for k in range(n))*m.pi/(2*n)
    cost2=m.pi*m.fsum(m.cos(k*m.pi/n)**4 for k in range(-n//2,n//2))*m.pi/n
    h=a/100
    s=a/32
    R=radius(a+s,T)
    late=radius(T,T)
    dd=-3*a*m.hypot(a,1)**-5
    ddd=3*(4*a*a-1)*m.hypot(a,1)**-7
    step=1e-6*a
    slope=radius(a+step,T)**2/step
    out={'cost':[cost1,cost2],
         'birth':[64*T*f(a,0,T),dd,ddd,-6*dd/ddd,slope],
         'thin':[h,s,R,R-s-2*h],
         'late':[T-late,f(T,late,T)*64*T,f(T,T-a,T)*64*T,f(T,T,T)*64*T],
         'rotate':[1/(8*T*(1+1/(256*T*T))),17*T**-2]}
    diff=0.
    gap=m.inf
    for i in range(-16,17):
        r=T+i/4
        x,y=r+T,r-T
        ft=(b(x)-b(y))/(2*r)
        fr=(b(x)+b(y))/(2*r)-(B(x)+B(y))/(2*r*r)
        E=2*m.pi*r*r*(ft*ft+fr*fr)
        y1=b(y)
        y2=b(x)
        w=(B(x)+B(y))/r
        diff=max(diff,abs(E-m.pi*(y1*y1+y2*y2-w*(y1+y2)+w*w/2)))
        gap=min(gap,E-m.pi*y1*y1+4*m.pi*(y1+y2)/T)
    out['shell']=[diff,gap]
    err=0.
    for i in range(65):
        q=m.sqrt(2)*i/64
        err=max(err,abs(A(q)-m.sin(2*m.asin(q/2))))
    out['area']=[err]
    slack=1.
    eq=0.
    for i in range(1,32):
        u=i/32
        for j in range(9):
            c=m.cos(j*m.pi/8)
            s=m.sin(j*m.pi/8)
            x,y=u+(1-u)*c,(1-u)*s
            lhs=(u-u*x)**2+(u*y)**2
            rhs=u*(1-u)*(1-x*x-y*y)
            eq=max(eq,abs(lhs-rhs))
            D=(1-m.hypot(x,y))/2
            slack=min(slack,D-lhs)
    out['path']=[eq,slack]
    out['broad']=bounds(2.**32,.75)
    for k in (48,72,96):
        out['small'+str(k)]=bounds(2.**k,2.**(-k/6))
    return out

replay_data = compute_data
