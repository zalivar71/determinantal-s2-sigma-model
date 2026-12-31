from pathlib import Path
import math as m
import cmath as cm
import json
import numpy as np
p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

I=np.eye(2,dtype=complex)
O=I*0
i=np.array([[1j,0],[0,-1j]])
j=np.array([[0,1.],[-1.,0]])
k=i @ j

def adj(X):
    return np.trace(X)*I-X

def pair(b,u,z):
    d=m.sqrt(1-b*b)
    w=cm.sqrt(d*d+b*b*z*z)
    def T(side):
        return -cm.cos(m.pi*w)*I+cm.sin(m.pi*w)/w*(d*k+side*b*z*u)
    return adj(T(-1)) @ T(1)

def samples(n):
    out=[]
    for t in range(2*n+1):
        z=cm.exp(2j*m.pi*t/(2*n+1))
        out.append(pair(.24,i,z) @ pair(.20,j,1/z)+1e-8*(z**3*i+z**(-2)*j)/2)
    return np.array(out)

def solve(y,mdeg):
    n=len(y)//2
    coeff=np.fft.fft(y,axis=0)/len(y)
    def Y(l):
        return coeff[l] if abs(l)<=n else O
    # X_0=I-sum X_i. Transpose the two row equations into a single tall system.
    U=np.block([[(Y(a-b)-Y(a)).T for b in range(1,mdeg+1)] for a in range(1,n+mdeg+1)])
    rhs=np.vstack([-Y(a).T for a in range(1,n+mdeg+1)])
    X=[x.T for x in np.split(np.linalg.lstsq(U,rhs,rcond=None)[0],mdeg)]
    X=[I-sum(X)]+X
    XY={a:sum(x @ Y(a-b) for b,x in enumerate(X)) for a in range(-n,n+mdeg+1)}
    return X,XY

def mag(x):
    return float(np.linalg.norm(x,ord=2))

def estimate():
    n=18
    X,T=solve(samples(n),12)
    pos=sum(mag(v) for a,v in T.items() if a>0)
    xn=sum(map(mag,X))
    s,t=2*m.pi*.24,2*m.pi*.20
    # include slack in observed samples and in the residual
    eta=(2*n+1)*1.01e-8+2*(s+t)**(n+1)/m.factorial(n+1)/(1-(s+t)/(n+2))
    r=pos+1e-11+eta*xn
    cert=[eta,xn,pos,r,2*m.exp(s+t)*r,2*m.exp(2*t)*r+eta*xn]
    z=.5
    aa=adj(sum(q*z**a for a,q in enumerate(X)))
    bb=sum(q*z**(-a) for a,q in T.items() if a<=0)
    A=pair(.24,i,z)
    B=pair(.20,j,z)
    out=[mag(A-I),mag(B-I),mag(A @ B-B @ A),mag(aa-A),mag(bb-B),mag(adj(X[0])-I),mag(T[0]-I)]
    return cert,out

def cells():
    # A pure segment of a great circle of angular length .3 and physical width 1.
    n=16
    v=.3
    P=I
    for a in range(n):
        t=a*v/n
        q=np.array([m.cos(t),m.sin(t),0])
        b=np.array([m.cos(t+v/n),m.sin(t+v/n),0])
        vec=np.cross(q,b-q)
        P=(I+vec[2]*k/2) @ P
    H=cm.cos(.15)*I+cm.sin(.15)*k
    M=1+v*v
    return [mag(P-H),1.5*m.exp(M)*M*M/n]

def compute_data():
    cert,out=estimate()
    g=np.array([.25,.4])
    v=np.array([.21,-.3])
    f=-g @ v
    h=m.sqrt(1+g @ g+v @ v+f*f)
    t=.5
    missing=[]
    for n in (1,0):
        angle=m.pi*n*(2-t-1/t)
        missing.append(mag(cm.cos(angle)*I+cm.sin(angle)*k-I))
    a=pair(.24,i,.5)
    b=pair(.20,j,.5)
    return dict(cert=cert,output=out,cell=cells(),gap=missing,
       directed=[float(np.linalg.norm(v+g)/2),float(np.linalg.norm(v-g)/2),h,float(f)],
       retrace=[mag(adj(a) @ a @ adj(b) @ b-I),mag(adj(b) @ b @ adj(a) @ a-I)])

replay_data = compute_data
