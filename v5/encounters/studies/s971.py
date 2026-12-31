from pathlib import Path
import math as m
import cmath as cm
import json
import numpy as np
import mpmath as mp
p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def cross(x,y):
    return x[0]*y[1]-x[1]*y[0]

def jet(spatial):
    U=np.array([.3,-.4])
    G=np.array([.5,.1])
    mid=np.array([.2,.35]) if spatial else np.zeros(2)
    last=np.array([-.1,.2]) if spatial else np.zeros(2)
    g=np.column_stack([G,mid,last])
    M=np.eye(2)+g @ g.T-np.outer(U,U)
    L=m.sqrt(np.linalg.det(M))*np.linalg.inv(M)
    pi=L @ U
    return U,G,pi,L @ G

def curvature(t,spatial):
    u,g,pi,z=jet(spatial)
    a=1-(t+1/t)/2
    b=(1/t-t)/2
    # tangential component of partial_t Pi - partial_x Lambda G
    remainder=np.array([.11,-.19]) if spatial else np.zeros(2)
    deriv=np.array([-b*remainder[1]/2,b*remainder[0]/2,
        a*cross(u,g)+b/2*(cross(u,pi)-cross(g,z))],dtype=complex)
    deriv[2]-=cross(a*u+b*z,a*g+b*pi)/2
    return np.r_[deriv.real,deriv.imag].tolist()

def balance(t):
    u,g,pi,z=jet(False)
    p=-pi @ g
    h=m.sqrt(1+pi @ pi+g @ g+p*p)
    a,b=1-(t+1/t)/2,(1/t-t)/2
    r,l=(pi+g)/(2*h),(pi-g)/(2*h)
    Ax=(1-t)*r*h-(1-1/t)*l*h
    At=(1-t)*r*(1-p)+(1-1/t)*l*(1+p)
    wr,wl=(h-1-p)/2,(h-1+p)/2
    vr,vl=(p-1)/h,(p+1)/h
    return [float(v) for v in (h,p,wr+wl,wr*vr+wl*vl,
        wr*vr-wl*vl,vr**2+(u+vr*g) @ (u+vr*g),vl**2+(u+vl*g) @ (u+vl*g),
        np.linalg.norm(Ax-a*g-b*pi),np.linalg.norm(At-a*u-b*z))]

def prod(x,y):
    a,b=x[0],x[1:]
    c,d=y[0],y[1:]
    return np.r_[a*c-b @ d,a*d+c*b+np.cross(b,d)]
def inv(q):
    return q*np.array([1,-1,-1,-1])
def word(t):
    def circle(s):
        w=np.array([-.6*t*s,0,-.8])
        r=cm.sqrt(w @ w)
        return -np.r_[cm.cos(m.pi*r),cm.sin(m.pi*r)*w/r]
    A,B=circle(1),circle(-1)
    return prod(prod(inv(B),inv(A)),prod(B,A))
def test_word():
    t=.5
    C=word(t)
    unit=np.array([1.,0.,0.,0.])
    Z=prod(inv(C),C)
    coeff=np.zeros(4,dtype=complex)
    back=coeff.copy()
    for j in range(64):
        z=cm.exp(2j*m.pi*j/64)
        coeff+=word(z)/z/64
        v=m.pi*(1-1/z)
        back+=np.array([cm.cos(v),cm.sin(v),0,0])/z/64
    return [float(x) for x in (C[0].real,np.linalg.norm(Z-unit),
        np.linalg.norm(prod(C,Z)-C),np.linalg.norm(coeff),np.linalg.norm(back))]

def compute_data():
    tau=3
    with mp.workdps(24):
        avg=lambda f:mp.quad(lambda x:f(x)*mp.exp(-2*x*x),[-mp.inf,mp.inf])/mp.sqrt(mp.pi/2)
        left=avg(lambda x:((2+tau)*x+1)**2)+avg(lambda y:4*y*y)
        rhs=avg(lambda x:4*x*x+(tau*x+1)**2)+avg(lambda y:4*y*y)
    def overlap(a,b):
        marks=range(a+b)
        return len(set(marks[b:])&set(marks[:a]))
    return dict(planar=balance(.5),zero=curvature(.5,False),real=curvature(.5,True),
                circle=curvature(.6+.8j,True),word=test_word(),
                overlap=[overlap(a,b) for a,b in [(4,4),(7,3),(3,7)]],
                weight=[float(left),float(rhs),float(left-rhs)])

replay_data = compute_data
