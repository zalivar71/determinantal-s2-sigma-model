from pathlib import Path
import math as m
import json

p = Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
def add(x,y,t=1):
    return tuple(a+t*b for a,b in zip(x,y))
def scale(x,t):
    return tuple(t*a for a in x)
def norm(x):
    return m.sqrt(dot(x,x))
def mul(q,v):
    return (q[0]*v[0]-dot(q[1:],v[1:]),)+add(add(cross(q[1:],v[1:]),q[1:],v[0]),v[1:],q[0])
def rotate(q,v):
    return mul(mul(q,(0,)+v),(q[0],)+scale(q[1:],-1))[1:]
def det(rows):
    if len(rows)==1:
        return rows[0][0]
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in rows[1:]]) for i,x in enumerate(rows[0]))
def quad(f):
    return m.tau*m.fsum(f(m.tau*i/96) for i in range(96))/96
def solve(f,l,r):
    if not f(l)>0>f(r):
        raise ValueError('bracket')
    for _ in range(46):
        c=(l+r)/2
        if f(c)>0:
            l=c
        else:
            r=c
    return (l+r)/2

def params(delta):
    def speed(x,k):
        return m.sqrt(k+delta**2*(1+m.cos(x)**2)/4)
    k=solve(lambda k:quad(lambda x:1/speed(x,k))-m.pi,2.,5.)
    length=m.hypot(delta,1-k-delta**2/2)
    def rate(x):
        r=delta*m.cos(x)
        return (k-1+r*r/2)/length/(1-r*r/length**2)/speed(x,k)
    return k,quad(rate)

def compute_data():
    n=64
    turns=2*n
    L=m.tau*n
    delta=solve(lambda d:params(d)[1]-m.pi*(1-1/n),.05,.8)
    k,angle=params(delta)
    c,h=(1.,0.,0.),(0.,0.,1.)
    axis=(-delta,0.,k-1+delta*delta/2)
    axis=scale(axis,1/norm(axis))
    def rhs(x,y):
        r=delta*m.cos(x)
        u=m.sqrt(k+delta**2*(1+m.cos(x)**2)/4)
        q=y[:4]
        return scale(mul(q,(0.,r/2,0.,.5))+rotate(q,h)+(1.,r),1/u)
    y=(1.,0.,0.,0.,0.,0.,0.,0.,0.)
    samples=[]
    step=m.tau/1024
    for i in range(1024):
        x=i*step
        if i in (0,160,368,600,832):
            samples.append((rotate(y[:4],c),y[4:7]))
        a=rhs(x,y)
        b=rhs(x+step/2,add(y,a,step/2))
        d=rhs(x+step/2,add(y,b,step/2))
        e=rhs(x+step,add(y,d,step))
        y=add(y,add(add(a,e),add(b,d),2),step/6)
    q=(1.,0.,0.,0.)
    Q=(0.,0.,0.)
    for _ in range(turns):
        Q=add(Q,rotate(q,y[4:7]))
        q=mul(q,y[:4])
    change=add(Q,h,-L)
    ref=(m.cos(angle/2),)+scale(axis,m.sin(angle/2))
    rows=[(1.,)+u+(dot(u,cross(add(Q,z,-1),change)),) for u,z in samples]
    return dict(params=[delta,k,angle],period=[y[7],y[8],norm(add(ref,y[:4],-1))],
                lift=list(q),charge=[norm(cross(Q,axis)),norm(change),-change[2],L],
                minor=abs(det(rows)),identities=identities(),
                costs=[L*L/width for width in (2*L,4*L,8*L)])

def identities():
    import sympy as s
    lam,r,k,d,xi=s.symbols('l r k d xi')
    M=s.Matrix
    w=M([lam*r,lam**2*d,1-lam**2*(k+r*r/2)])
    v=M([r,0,1/lam])
    wprime=w.diff(r)*d-w.diff(d)*(k*r+r**3/2)
    a,b,c=s.symbols('a b c')
    f=M([a,b,c])
    vel=f.cross(v.subs(lam,xi))
    residue=lam/(lam-xi)*(vel-f.cross(v))
    sym=(residue+s.diag(1,-1,-1)*residue.subs(lam,-lam))/2
    # In the oriented frame N, N_s, N x N_s, N_a = a N_s + b H.
    n,t,H=M([1,0,0]),M([0,1,0]),M([0,0,1])
    na=a*t+b*H
    F=n.dot(na.cross(t))
    curvature=(na-na.dot(t)*t).dot(H)
    tests=[wprime-w.cross(v),sym-M([b/xi,0,0]),na.cross(t)-F*n,
           M([curvature+F]),M([(-H.cross(f)).dot(t)+f.dot(n)])]
    return [int(s.simplify(u.norm() if hasattr(u,'norm') else u)!=0) for u in tests]

replay_data = compute_data
