from pathlib import Path
import math
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
P=1009
I=np.eye(3,dtype=np.int64)
A,B,C=I
O=0*I
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def inv(v):
    return pow(int(v),-1,P)

def rank(rows):
    basis={}
    for v in rows:
        v=v%P
        for i in range(len(v)):
            if v[i]:
                if i not in basis:
                    basis[i]=v*inv(v[i])%P
                    break
                v=(v-v[i]*basis[i])%P
        if len(basis)==len(v):
            break
    return len(basis)

def rev(w):
    return [-k for k in w[::-1]]

def word(r):
    w=[2]
    for j in range(r):
        w=[1]+w+[-1]+rev(w)
    w0=w[:]
    z=[]
    for i in w:
        if z and z[-1]==-i:
            z.pop()
        else:
            z.append(i)
    while z and z[-1]==-z[0]:
        z=z[1:-1]
    return w0,z

def axes(w,rot=False):
    y,z=B,C
    if rot:
        y,z=(3*B+4*C)*inv(5)%P,(-4*B+3*C)*inv(5)%P
    return [(y if abs(k)==1 else z)*(1 if k>0 else -1)%P for k in w]

def hat(u):
    x,y,z=u
    return np.array([[0,-z,y],[z,0,-x],[-y,x,0]],dtype=np.int64)%P

def frame(path,z):
    c=(1-z*z)*inv(1+z*z)%P
    s=2*z*inv(1+z*z)%P
    f=I
    for u in path:
        h=hat(u)
        f=f @ ((I+s*h+(1-c)*(h @ h%P))%P)%P
    return f

def cols(r,t,extra):
    a=1-t*t
    rows=[]
    for j,v in enumerate(I):
        k=1 if j else 2
        rows.extend([v*(t**k*a%P),v*(t**k*(k*a+2*t*t)%P)])
    for k in range(1,r+1):
        for v in ([B,C] if k%2 else [A]):
            rows.append(v*(t**k*a*a%P))
    if extra:
        for k in range(3):
            for v in ([B,C] if k%2 else [A]):
                rows.append(v*(pow(inv(t),k,P)*a*a%P))
    return np.array(rows).T*t**2%P


from fractions import Fraction as Q
from math import factorial as fac

def ranks(n):
    w=word(2)[1]
    d=axes(w)
    idle=axes(w[:4]+rev(w[:4]))
    def test(path):
        fs=[frame(path,z) for z in range(9)]
        def gen():
            for t in range(2,n+9):
                a=cols(n,t,True)
                for f in fs:
                    yield from np.hstack((a,f @ a))%P
        return [rank(row for f in fs for row in np.hstack((I,f))),rank(gen())]
    return test(d)+test(idle)

Id=I.astype(object)*Q(1)
zero=Id*0
Y=np.array([[0,0,1],[0,0,0],[-1,0,0]],dtype=object)
Z=np.array([[0,-1,0],[1,0,0],[0,0,0]],dtype=object)
s=L=Q(1,2)

def lower_exp(x,k):
    return x**k/fac(k)

def expmat(h,m):
    r=[Id]
    for j in range(1,m+1):
        r.append((r[-1] @ h)*Q(1,j))
    return r

def exact_solve(a,b):
    # A_i on left. Solve three rows together with rational elimination.
    x=np.hstack((a.T,b.T))
    n=len(x)
    for i in range(n):
        k=next(k for k in range(i,n) if x[k,i])
        x[[i,k]]=x[[k,i]]
        x[i,i:]=x[i,i:]* (Q(1)/x[i,i])
        for j in range(n):
            if i!=j and x[j,i]:
                x[j,i:]-=x[j,i]*x[i,i:]
    return x[:,n:].T

def bound(m):
    return max(sum(abs(x) for x in m.flat),Q(0))

def direct(l,n=60):
    # theta(z) with z=a*b, (z theta')'=cos(theta)
    cs,sn=[Q(1)],[Q(0)]
    for j in range(1,n+1):
        sj=sum(cs[k-1]*cs[j-k]/k for k in range(1,j+1))/j
        cj=-sum(cs[k-1]*sn[j-k]/k for k in range(1,j+1))/j
        sn.append(sj)
        cs.append(cj)
    val=sum((cs[i]*sn[j]-sn[i]*cs[j])*(l*s)**(i+j)/((i+1)*(i+j+2))
            for i in range(n+1) for j in range(n+1-i))
    return val*s*s/2

def certificate(n,l,noise=Q(0),m=12):
    c=expmat(-l*Y,n)
    c[1]+=noise*Y
    f=expmat(s*Z,m)
    cf={j:sum((c[k].T @ f[j+k] for k in range(n+1) if 0<=j+k<=m),zero.copy())
        for j in range(-m,2*m+1)}
    left=np.block([[cf[j-i] for j in range(1,m+1)] for i in range(1,m+1)])
    right=np.hstack([-cf[j] for j in range(1,m+1)])
    poly=[Id]+list(np.hsplit(exact_solve(left,right),m))
    residual=[bound(sum((poly[i] @ cf[j-i] for i in range(m+1)),zero.copy()))
              for j in range(1,2*m+1)]
    gamma=max(bound(poly[i])/lower_exp(s,i) for i in range(m+1))
    v=lower_exp(s,m+1)/(1-s/(m+2))
    def error(i):
        N=n+1
        e=sum(lower_exp(L,k-i)*residual[k-1] for k in range(i,2*m+1))
        # e^x <= 1/(1-x) for 0<=x<1, e^1<3
        tail=lower_exp(L,N)*lower_exp(2*s,N+i)/(1-2*s*L/((N+1)*(N+i+1)))
        tail/=1-2*s*L/(N+i+1)
        low=noise*lower_exp(2*s,1+i)/(1-2*s*L/(2+i))
        return e+gamma*(tail+low+3*sum(map(bound,c))*v)
    val=(poly[2][1,2]-poly[2][2,1])/2
    radius=error(2)+s*error(1)
    actual=direct(l)
    remainder=2*s*s*(2*s*l)**61/(1-2*s*l)
    if abs(val-actual)+remainder>=radius:
        raise ValueError('independent estimate')
    return list(map(float,(val,radius,actual,abs(val-actual),gamma,max(residual[:m]))))

def record(j):
    n=5
    x=np.linspace(0,float(L),j+1)
    pts=np.column_stack([np.cos(x),0*x,np.sin(x)])
    m=[I.astype(float)]+[O.astype(float)]*n
    for v,w in zip(pts,pts[1:]):
        h=np.cross(np.eye(3),np.cross(v,w))
        for k in range(n,0,-1):
            m[k]=m[k] @  (I-h)+m[k-1] @ h
        m[0]=m[0] @ (I-h)
    ex=expmat(-L*Y,n)
    err=sum(np.linalg.norm(m[i] @ m[0].T-np.array(ex[i],dtype=float)) for i in range(1,n+1))
    k=math.exp(2*float(L))
    return [float(err),k*(1+k)*3*float(L)**2/j]

def compute_data():
    d={}
    for n in (2,4,6):
        d['rank'+str(n)]=ranks(n)
        d['degree'+str(n)]=certificate(n,L)
    d['small']=certificate(6,Q(1,100000))
    d['noise']=certificate(6,Q(1,100000),Q(1,10000))
    d['positions']=record(24)+record(96)
    return d

replay_data = compute_data
