from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

D=4.
tau=8.5
Y,Z=.75,-.25

def profile(x):
    r=1-x*x
    val=np.exp(1-1/r)
    logder=-2*x/r**2
    return val,logder*val,(logder**2-2/r**2-8*x*x/r**3)*val

def moments(n):
    x,w=np.polynomial.legendre.leggauss(n)
    a,d,_=profile(x)
    return [w @ v for v in (a,a*a,a**3,d*d,(x*d)**2)]

M,I,C,E,E2=moments(176)
def H(t):
    return 6*I-9*(t*t*E+E2)
def G(t):
    return M*H(t)-2*C*(t+2*D)

def source(a,c,y,z,affine=False):
    f,g,h=(y,1.,0.) if affine else (y*y-z*z,4*(y*y+z*z),16*(y*y-z*z))
    return -4*a[1]**2*c[2]*f**3+8*a[0]*a[1]*c[1]*f*g-1.5*a[0]**2*c[0]*h

def direct():
    def grad(t,x,y,z,l,r):
        a,b,_=profile(t-x)
        c,d,_=profile(t+x)
        f=y*y-z*z
        return np.array([f*(l*b+r*d),f*(-l*b+r*d),2*y*(l*a+r*c),-2*z*(l*a+r*c)])
    def cubic(point,l,r):
        def J(x):
            v=grad(*x,l,r)*[1,-1,-1,-1]
            return .5*v*(v[0]**2-v[1:] @ v[1:])
        step=1e-5
        return -sum((J(point+step*d)[i]-J(point-step*d)[i])/(2*step)
                    for i,d in enumerate(np.eye(4)))
    err=[]
    for t,x,y,z in [(.22,.31,Y,Z),(.1,-.28,.4,.7),(-.21,-.37,.7,-.31)]:
        a,c=profile(t-x),profile(t+x)
        for s in [-1,1]:
            pt=np.array([t,x,y,z])
            mixed=cubic(pt,1,s)-cubic(pt,1,0)-cubic(pt,0,s)
            err.append(abs(mixed-s*source(a,c,y,z)-source(c,a,y,z)))
    return max(err)

def cone(n):
    x,w=np.polynomial.legendre.leggauss(n)
    u,v=x[:,None],x[None,:]
    a,c=profile(u),profile(v)
    errors=[]
    zeros=[]
    for pos in (-D,0,D):
        U,V=tau-pos,tau+pos
        radius=np.sqrt((U-u)*(V-v))
        for affine in [False,True]:
            P=Q=0.
            for j in range(12):
                phi=m.tau*j/12
                y,z=Y+radius*m.cos(phi),Z+radius*m.sin(phi)
                P+=np.sum((w[:,None]*w[None,:])*source(a,c,y,z,affine))/48
                Q+=np.sum((w[:,None]*w[None,:])*source(c,a,y,z,affine))/48
            for s in [1,-1]:
                if affine:
                    zeros.append(abs(s*P+Q))
                else:
                    expect=M*(Y*Y-Z*Z)*(H(V)+s*H(U))
                    errors.append(abs(s*P+Q-expect)/(1+abs(expect)))
    return [max(errors),max(zeros)]

def readings():
    def scalar(t,x,s,solo=False):
        U,V=t-x,t+x
        if solo:
            return -2*C*((V+2*D)+s*(U+2*D))
        return G(V)+s*G(U)
    def derivatives(t,x,s,solo=False):
        h=.001
        return np.array([(scalar(t+h,x,s,solo)-scalar(t-h,x,s,solo))/(2*h),
                         (scalar(t,x+h,s,solo)-scalar(t,x-h,s,solo))/(2*h)])
    err=[]
    for x in (-D,0,D):
        for s in (-1,1):
            dt,dx=derivatives(tau,x,s)
            a,b=derivatives(tau,x,s,True)
            signal=np.array([dt-a,-dx+b])/(36*M*E)
            err.append(max(abs(signal-([-tau,x] if s==1 else [-x,tau]))))
            err.append(abs(-dt*dx+4*(18*M*E)*x*(2*C+18*M*E*tau)))
    return [max(err),36*M*E,G(tau-D)*G(tau+D)-4*C*C*(tau+D)*(tau+3*D)]

def side(R):
    def density(t):
        values=[]
        for s in [1,-1]:
            b,c=G(t+D),G(t-D)
            h=-2*C-18*M*E*(t+D)
            j=-2*C-18*M*E*(t-D)
            # Integrate w on disk, angular means of f^2 and grad f squared.
            values.append(m.pi*R**6/12*((h+s*j)**2+(h-s*j)**2)
                          +m.pi*R**4*(b+s*c)**2)
        return values[0]-values[1]
    def flux(t,s):
        b,c=G(t+D),G(t-D)
        h=-2*C-18*M*E*(t+D)
        j=-2*C-18*M*E*(t-D)
        return -sum((h+s*j)*(b+s*c)*R**2*m.cos(2*m.tau*i/16)**2*2*R
                    for i in range(16))*m.tau*R/16
    step=1e-4
    derivative=(density(tau+step)-density(tau-step))/(2*step)
    return [derivative,abs((flux(tau,1)-flux(tau,-1))/derivative+1)]

def compute_data():
    a,b=side(.5)
    c,d=side(1.)
    result=dict(source=[direct()],cone=cone(72)+cone(144),read=readings(),side=[a,c/a,b,d])
    return {k:[float("%.6g"%x) for x in v] for k,v in result.items()}

replay_data = compute_data
