from pathlib import Path
import math
import json
import numpy as np
from numpy.linalg import inv,det,norm
p=Path(__file__).resolve().parents[1]
def encode(x):return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'
def boost(u):
    return np.array([[1.,u],[u,1.]])/math.sqrt(1-u*u)

def quad(a,th,t,x,f,df):
    b=math.sqrt(1-a*a)
    C,S=math.cos(th),math.sin(th)
    c2=1-a*a*C*C
    n=np.zeros((4,2))
    n[0,0]=a*C
    n[1,1]=a*S
    w=df.copy()
    w[:2]+=np.outer([x,t],[-f[1],f[0]])
    g=np.diag([-1,b*b,1,1])+n @ n.T
    m=n @ w.T+w @ n.T
    k=w @ w.T-(f @ f)*(n @ n.T)+np.outer(n @ f,n @ f)
    y=inv(g) @ m
    full=-math.sqrt(-det(g))*(np.trace(inv(g) @ k)+np.trace(y)**2/4-np.trace(y @ y)/2)
    u,l=w[:2]
    law=u @ u-l @ l+a*a*((S*f[0])**2-(C*f[1])**2)
    law+=a*a/c2*((C*u[0]+S*l[1])**2-(C*l[0]+S*u[1])**2)
    law-=np.sum(w[2:,0]**2+b*b*w[2:,1]**2)
    return float(full),float(law)

def hessian():
    out=[]
    for j in range(1,10):
        a=.15+.08*j
        v=-.95+.19*j
        th=.271*j
        t,x=np.sin(1.7*j),np.cos(j)
        f=np.array([.3*j-.5,-.4])
        df=np.cos(np.arange(8)*.72+j).reshape(4,2)
        ref,law=quad(a,th,t,x,f,df)
        dd=df.copy()
        dd[:2]=boost(-v) @ df[:2]
        t1,x1=boost(-v) @ [t,x]
        other,same=quad(a,th,t1,x1,f,dd)
        out.append([a,v,ref,law,other,same])
    return out

def field(a,v,t,s):
    h=math.sqrt(1-v*v)
    z=a*(s-v*t)/h
    return np.array([v*np.cos(a*t)-h*np.sin(a*t)*np.tanh(z),
                     v*np.sin(a*t)+h*np.cos(a*t)*np.tanh(z),h/np.cosh(z)])
def data(a,v,t,s):
    e=1.e-25
    return (field(a,v,t,s),field(a,v,t+1j*e,s).imag/e,field(a,v,t,s+1j*e).imag/e)
def basis(a,v,xi,kind):
    b=math.sqrt(1-a*a)
    h=math.sqrt(1-v*v)
    if kind=='uniform':
        n=np.array([1.,0,0])
        e=np.array([0.,1,0])
        f=np.cross(n,e)
        return n,a*e,np.zeros(3),e,f
    n,nt,ns=data(a,v,0,h*xi)
    f=ns/norm(ns)
    e=np.cross(f,n)
    if kind=='static':
        return n,np.zeros(3),a*f,e,f
    return n,nt,ns,e,f

def record(a,v,u,d,eps,pol,xi=0.,kind='centre'):
    b=math.sqrt(1-a*a)
    n,nt,ns,e,f=basis(a,v,xi,kind)
    py=eps*(pol[0]*e+pol[1]*f)
    # Independent canonical conversion and physical flux on the unmodified map
    G=np.stack([ns/b,np.zeros(3),np.zeros(3)],axis=1)
    mat=np.eye(3)+G @ G.T-np.outer(nt,nt)
    lam=math.sqrt(det(mat))*inv(mat)
    pi=lam @ nt
    H=math.sqrt(det(mat)+0.)+pi @ nt
    W=H-b-a*np.cross(n,pi)[2]
    flux=a*np.cross(n,lam @ G[:,0])[2]
    base=np.diag([-1,b*b,1,1])
    N=np.stack([nt,ns,py,np.zeros(3)])
    L=np.eye(4)
    L[:2,:2]=boost(u)
    g=L.T @ (base+N @ N.T) @ L
    means=[]
    roots=[]
    for sign in (1,-1):
        ray=np.array([1,sign*d,0.,0.])
        q=np.roots([g[2,2],2*(g[2] @ ray),ray @ g @ ray])
        if np.max(abs(q.imag))>0: raise ValueError('no rays')
        means.append(float(q.real.mean()))
        roots.append(sorted(q.real.tolist()))
    A=-sum(means)/2
    B=(means[1]-means[0])/(2*d)
    p0=nt @ py/(1+py @ py)
    q0=ns @ py/(1+py @ py)
    projected=boost(u) @ [p0,q0]
    return dict(a=a,v=v,u=u,d=d,eps=eps,pol=pol,xi=xi,kind=kind,roots=roots,
                A=A,B=B,direct=projected.tolist(),W=W,flux=flux,energy=H,
                norm=B**2-A**2,drift=(v-u)/(1-v*u))

def pulse():
    # derivative of the integral solution with respect to the centre
    def f(t):
        return math.exp(1-1/(1-4*(t-1)**2)) if abs(t-1)<.5 else 0
    out=[]
    for m in (32,64,128):
        h=1/m
        out.append(sum(f(1+h*i/m) for i in range(-m,m+1))/(2*(2*m+1)))
    return out

def compute():
    cases=[(.42,-.71,.12),(.6,0.,-.43),(.72,.58,-.34),(.88,.81,.62)]
    rows=[]
    for a,v,u in cases:
        for obs in (u,v):
            for d,eps,pol in ((.37,.16,[.6,-.8]),(.76,-.07,[0.,1.])):
                rows.append(record(a,v,obs,d,eps,pol))
        for mode,pol in [('uniform',[.6,-.8]),('uniform',[0.,1.]),('static',[.6,-.8]),('blind',[1.,0.])]:
            rows.append(record(a,v,v,.37,.16,pol,kind=mode))
        for pol in ([.6,-.8],[.8,.6]):
            rows.append(record(a,v,v,.41,.13,pol,.91,'side'))
    # A passive relabelling of the v=0 map has unequal first derivative lengths
    a=.6
    v=.58
    _,t,s=data(a,0,0,0)
    naive=boost(-v) @ np.stack([t,s])
    _,nt,ns=data(a,v,0,0)
    return dict(rows=rows,quad=hessian(),arrival=pulse(),
                naive=[float(naive[0] @ naive[1]),float(nt @ ns)])
