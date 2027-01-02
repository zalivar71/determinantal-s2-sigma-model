from pathlib import Path
import math
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
I=np.eye(3)
pi=math.pi

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def norm(a):
    return float(np.linalg.norm(a))

def rot(u,v):
    # Moving frame generator is uZ-vY.
    k=np.array([[0.,-u,-v],[u,0.,0.],[v,0.,0.]])
    x=math.hypot(u,v)
    if x==0:
        return I
    return I+(math.sin(x)/x)*k+2*(math.sin(x/2)/x)**2*(k @ k)

def exact(path):
    u0=v0=b=0.
    r=I
    for u,v in path:
        b+=(u0*v-v0*u)/2
        u0+=u
        v0+=v
        r=r @ rot(u,v)
    return r,np.array([u0,v0]),b

def pass_arcs(path,theta,ds):
    # Arc-length parameters replace smooth flat clocks at junctions.
    for u,v in path:
        steps=48
        def rhs(z):
            f=(-u*np.sin(z)+v*np.cos(z))/steps
            a=np.empty_like(z)
            a[0]=0
            a[1:]=np.cumsum((f[1:]+f[:-1])*(ds/2))
            return a
        for _ in range(steps):
            a=rhs(theta)
            b=rhs(theta+a/2)
            c=rhs(theta+b/2)
            d=rhs(theta+c)
            theta=theta+(a+2*b+2*c+d)/6
    return theta

def samples(path,h,eta,second):
    count=192
    ds=h/count
    # In initial coordinates of the second trial e -> h0, h0 -> -e.
    arcs=[(v,-u) for u,v in path] if second else path
    theta=pass_arcs(arcs,np.zeros(4*count+1),ds)
    frame=exact(path)[0]
    if second:
        frame=frame[:,[0,2,1]] @ np.diag([1,1,-1])
    out=[]
    for j in range(len(theta)):
        if j in (0,count,2*count,4*count):
            x=frame[:,0]+.4*eta*I[(j//count+second)%3]
            out.append(x/norm(x))
        if j<4*count:
            t=(theta[j]+theta[j+1])/2
            frame=frame @ rot(ds*math.cos(t),ds*math.sin(t))
    x,y,z,w=out
    k=float(np.dot(np.cross(x,y),z))/h**3
    k2=float(np.dot(np.cross(x,z),w))/(2*h)**3
    return k,(k2-k)/h,x,(y-x)/h

def bound(L,h,eta):
    M=1+L+L**2+6*L**3
    B=(1+2*L**2)*(1+L)+.75*M
    d=math.sqrt(2)*(L**2*h+B*h*h+3*eta/h**3)
    b=3*B*h+27*eta/(8*h**4)
    r=math.hypot(eta,math.sqrt(2)*((1+L)*h/2+2*eta/h))
    return d,b,r

def probe(path,h,eta):
    L=sum(math.hypot(*x) for x in path)
    r,d,b=exact(path)
    u,a,x,t=samples(path,h,eta,0)
    v,c,_,s=samples(path,h,eta,1)
    de,be,re=bound(L,h,eta)
    return [b,a,c,be,norm(np.array([-v,u])-d)/de,abs((a+c)/2-b)/be,
            norm(np.column_stack([x,t,s])-r)/re,abs(a-c-u*v)/(2*be+2*L*de+de**2),norm(r-I)]

def wedge(x,y):
    return x[0]*y[1]-x[1]*y[0]

def parts(ds):
    prev=np.zeros(2)
    B=A=0.
    e=0.
    for i,d in enumerate(ds):
        D=prev+d
        old=B
        B+=sum(wedge(x,d) for x in ds[:i])/2
        A+=wedge(prev,D)/2
        e=max(e,abs(B-old-wedge(prev,D)/2))
        prev=D
    return float(B),float(abs(A-B)+e),norm(prev)

def compute_data():
    path=[(.3,.05),(-.19,.33),(-.12,-.16)]
    reverse=[(-u,-v) for u,v in path[::-1]]
    arcs=path+reverse
    q=np.linspace(0,.27,61)
    original=q+q*q
    mid=pass_arcs(path,original,q[1])
    final=pass_arcs(reverse,mid,q[1])
    r,d,b=exact(arcs)
    out={'hidden':[norm(mid-original),norm(final-original),norm(r-I),norm(d),abs(b)]}
    out['open']=probe(path,.0008,1e-15)
    out['circle']=probe([(pi*math.sqrt(2),pi*math.sqrt(2))],.0006,1e-14)
    # Dimensionless tests of exact assignments, not numerical source synthesis.
    a,b=I[:2,:2]
    c=math.sqrt(2)*a+math.sqrt(3)*b
    L=10. # upper bound on the prefix vector moduli in units of tau
    delta,beta=1e-5,1e-4
    # Guard for errors up to the stated upper bounds on all measured prefixes.
    aa=4*delta
    cc=2*(2*beta+L*delta+delta**2/2)
    value,e,z=parts([a,b,c,-a-b-c])
    # Here delta and beta only define abstract tolerances in units tau and tau^2.
    limit=4*cc+3*aa**2
    g=value-2*beta-limit
    S=4*aa
    length=math.sqrt(S*S+4*g)-S
    out['four']=[value,e,z,limit,g,length,abs(length**2/4+length*S/2-g)]
    out['relative']=[parts([a,a])[0],parts([a,b])[0]]
    # Timing margins in a,b with path plus its inverse, a single gap, two trials.
    width=4*sum(math.hypot(*x) for x in path)
    gap=1.
    probe_width=.32
    work=probe_width/2
    H=width+gap
    E=width/2
    out['schedule']=[gap-probe_width-work,2*H-H-E]
    return out

replay_data = compute_data
