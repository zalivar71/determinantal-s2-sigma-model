from pathlib import Path
import math
import json
import numpy as np


def encode(data):
    return json.dumps(data,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n'


X,Y,Z=np.array([[[0.,0.,0.],[0.,0.,-1.],[0.,1.,0.]],
                [[0.,0.,1.],[0.,0.,0.],[-1.,0.,0.]],
                [[0.,-1.,0.],[1.,0.,0.],[0.,0.,0.]]])
I=np.eye(3)
l=2*math.pi
coef=l**3/6+l**5/60+l**7/5040


def tr(a):
    return a.swapaxes(-1,-2)


def exp(a,J):
    a=a[:,None,None]
    return I+np.sin(a)*J+(1-np.cos(a))*(J @ J)


def series(w,b,m,T):
    if not m:
        return exp(b*(w**3-w),T)
    s=(b/(l*m))**(1/3)
    c=math.sqrt(1-s*s)
    z=w[:,None,None]*s*T
    norm=np.sqrt(c*c+(w*s)**2)
    a=exp(l*norm,(c*X+z)/norm[:,None,None])
    a=a @ exp(-l*norm,(c*X-z)/norm[:,None,None])
    return np.linalg.matrix_power(a,m)


def word(w,b,m,order):
    A=series(w,b,m,Y)
    B=series(w,b,m,Z)
    if order==0:
        return A @ tr(A)@B @ tr(B)
    if order<0:
        A,B=B,A
    return A @ B @ tr(A)@tr(B)


def response(b,m,order,n):
    w=1.1*np.exp(1j*l*np.arange(n)/n)
    A=word(w,b,m,order)
    err=np.max(abs(A-word(w,b,0,order)))
    joint=word(np.array([1.,1.+1e-5j]),b,m,order)
    ker=np.max(abs(joint[0]-I))
    charge=np.max(abs(joint[1].imag))*1e5
    def read(P):
        return -np.mean(P[:,0,2]/w)
    def rhs(P,t):
        k=read(P)
        return ((P @ Z-Z @ P)/w[:,None,None]+k*(P @ X),k,np.sin(t))
    h=l/(4*n)
    t,q=0j,0j
    for _ in range(4*n):
        a,x,f=rhs(A,t)
        c,y,g=rhs(A+h/2*a,t+h/2*x)
        d,z,j=rhs(A+h/2*c,t+h/2*y)
        u,v,k=rhs(A+h*d,t+h*z)
        A+=h/6*(a+2*c+2*d+u)
        t+=h/6*(x+2*y+2*z+v)
        q+=h/6*(f+2*g+2*j+k)
    return dict(b=b,m=m,order=order,n=n,kD=float(q.real),kC=float(read(A).real),
                imag=float(max(abs(q.imag),abs(read(A).imag))),ker=ker,Q=charge,
                ratio=float(q.real)/(coef*b*b),matrix_error=err)


def primitive(x,h):
    # Integrate each pair of subintervals by its quadratic interpolant.
    y=np.zeros_like(x)
    a,b,c=x[:-2:2],x[1::2],x[2::2]
    y[2::2]=np.cumsum(a+4*b+c)*h/3
    y[1::2]=y[:-2:2]+h*(5*a+8*b-c)/12
    return y


def direct(n,order):
    b=.02
    s=(b/l)**(1/3)
    c=math.sqrt(1-s*s)
    U=np.ones(n+1,complex)
    dirs={1:[1,1j,-1,-1j],-1:[1j,1,-1j,-1],0:[1,-1,1j,-1j]}
    step=l/n
    def rhs(A,V):
        return 1j*A*(primitive(A,step).conj()*V).imag
    for t in dirs[order]:
        for sign in [1,-1]:
            def value(j):
                ang=step*j if sign>0 else l-step*j
                return -1j*t*s*np.exp(1j*c*ang)
            for i in range(n):
                vm=value(i+.5)
                a=rhs(U,value(i))
                j=rhs(U+step*a/2,vm)
                k=rhs(U+step*j/2,vm)
                d=rhs(U+step*k,value(i+1))
                U+=step/6*(a+2*j+2*k+d)
    return dict(n=n,order=order,kD=float(primitive(U,step)[-1].imag),norm=max(abs(abs(U)-1)))


def growth(r):
    # exp(-r)*exp(-i*r*T), r=b*(y^3+y)
    def f(T):
        return math.exp(-r)*I-1j*(1-math.exp(-2*r))/2*T+(
            math.exp(-r)-(1+math.exp(-2*r))/2)*(T @ T)
    return float(np.linalg.norm(f(Y)@f(Z)@f(-Y)@f(-Z),ord=2))


def compute():
    cases=[(b,0) for b in (.04,.02,.01)]+[(.02,m) for m in (1,8,64,512)]
    return dict(coef=coef,rows=[response(b,m,t,n) for n in (32,64) for b,m in cases for t in (1,-1,0)],
                direct=[direct(n,t) for n in (128,256) for t in (1,-1,0)],
                growth=[growth(r) for r in (1,5,20)])
