import json
from pathlib import Path
from math import sin, cos, sqrt, pi, copysign
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def rot(i,t):
    R=np.eye(3)
    j,k=(i+1)%3,(i+2)%3
    R[j,j]=R[k,k]=cos(t)
    R[j,k]=-sin(t)
    R[k,j]=sin(t)
    return R

def trace_path(angle,k,steps):
    d=sqrt((1-abs(angle)/(2*pi*k))**(-2)-1)
    q=1/sqrt(1+d*d)
    dt=copysign(2*pi/steps,angle)
    def rate(t,x,y):
        c,s=cos(t),sin(t)
        z=-d*d/(1+d*d)*(-s*x+c*y)
        return c*z,s*z
    def column(x,y):
        x*=q  # exact radial departure
        for i in range(k*steps):
            t=i*dt
            a,b=rate(t,x,y)
            c,e=rate(t+.5*dt,x+.5*dt*a,y+.5*dt*b)
            f,g=rate(t+.5*dt,x+.5*dt*c,y+.5*dt*e)
            l,m=rate(t+dt,x+dt*f,y+dt*g)
            x+=dt*(a+2*c+2*f+l)/6
            y+=dt*(b+2*e+2*g+m)/6
        return x/q,y  # exact radial return
    return d,np.array([column(1.,0.),column(0.,1.)]).T

def embed(i,U):
    R=np.eye(3)
    ix=[(i+1)%3,(i+2)%3]
    R[np.ix_(ix,ix)]=U
    return R

def norm(A):
    return float(np.linalg.norm(A))

def compute_data():
    rows=[]
    for angle in (pi,-pi/2):
        for k in (1,4,16):
            for steps in (128,256):
                d,U=trace_path(angle,k,steps)
                err=norm(embed(0,U)-rot(0,angle))
                rows.append([angle,k,steps,d,2*d+2*pi*k*d,err,norm(U.T @ U-np.eye(2))])
    A=embed(0,trace_path(pi,4,256)[1])
    U=trace_path(-pi/2,4,256)[1]
    g=rot(0,.71) @ rot(2,-.44)
    h=rot(2,.37) @ rot(1,.95)
    def loop(R):
        # two different vertex frames, the closing edge has identity transport
        return (g.T @ h) @ (h.T @ R @ g)
    pairs=[]
    for i in (0,1):
        B=embed(i,U)
        D=.5*norm(A @ B-B @ A)**2
        C=3-np.trace(A @ B @ A.T @ B.T)
        X,Y=loop(A),loop(B)
        pairs.append([i,D,float(C),abs(D-.5*norm(X @ Y-Y @ X)**2),
                      float(abs(np.trace(A @ B)-np.trace(B @ A)))])
    A0,B0=rot(0,pi),rot(1,-pi/2)
    X,Y=rot(2,.013) @ A0,rot(0,-.021) @ B0
    delta=2*(norm(X-A0)+norm(Y-B0))
    return dict(circle=rows,pairs=pairs,reading=[norm(X @ Y-Y @ X),delta,
                abs(norm(A0 @ B0-B0 @ A0)-norm(X @ Y-Y @ X))])

replay_data = compute_data
